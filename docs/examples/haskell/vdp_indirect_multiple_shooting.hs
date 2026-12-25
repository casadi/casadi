--
--     MIT No Attribution
--
--     Copyright (C) 2010-2023 Joel Andersson, Joris Gillis, Moritz Diehl, KU Leuven.
--
--     Permission is hereby granted, free of charge, to any person obtaining a copy of this
--     software and associated documentation files (the "Software"), to deal in the Software
--     without restriction, including without limitation the rights to use, copy, modify,
--     merge, publish, distribute, sublicense, and/or sell copies of the Software, and to
--     permit persons to whom the Software is furnished to do so.
--
--     THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED,
--     INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A
--     PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
--     HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
--     OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
--     SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
--
import qualified Casadi as C
import qualified Casadi.SX as SX
import qualified Casadi.MX as MX
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi (DM, MX, SX, (!), (!.), all_, from, range, upto)

main :: IO ()
main = do
  -- Declare variables (use simple, efficient DAG)
  x0 <- SX.sym "x0"
  x1 <- SX.sym "x1"
  let x = C.vcat [x0, x1]

  -- Control
  u <- SX.sym "u"

  -- ODE right hand side
  let xdot = C.vcat [(1 - x1 * x1) * x0 - x1 + u, x0]

  -- Lagrangian function
  let l = x0 * x0 + x1 * x1 + u * u

  -- Costate
  lam <- SX.symVec"lam" 2

  -- Hamiltonian function
  let h = C.dot lam xdot + l

  -- Costate equations
  let ldot = -C.gradient h x

  -- The control must minimize the Hamiltonian, which is:
  putStrLn ("Hamiltonian:  " ++ show h)

  -- H is of a convex quadratic form in u: H = u*u + p*u + q, let's get the coefficient p
  let p = C.substitute (C.gradient h u) u (0 :: SX) -- 2*u + p, with u replaced by zero: p

  -- H's unconstrained minimizer is: u = -p/2
  -- We must constrain u to the interval [-0.75, 1.0], convexity of H ensures that the optimum is obtain at the bound when u_opt is outside the interval
  let uOpt = C.fmax (C.fmin (-p / 2) (1 :: SX)) (-0.75 :: SX)
  putStrLn ("optimal control:  " ++ show uOpt)

  -- Augment f with lam_dot and substitute in the value for the optimal control
  let f = C.substitute (C.vcat [xdot, ldot]) u uOpt

  -- Function for obtaining the optimal control from the augmented state
  let uFcn = Function.new "ufcn" [C.vcat [x, lam]] [uOpt]

  -- Formulate the DAE
  let dae = Map.fromList [("x", C.vcat [x, lam]), ("ode", f)]

  -- Augmented DAE state dimension
  let nX = 4

  -- End time
  let tf = 10 :: Double

  -- Number of shooting nodes
  let numNodes = 20

  -- Create an integrator (CVodes)
  let iopts = Map.fromList
        [ ("abstol", C.toValue (1e-8 :: Double)) -- abs. tolerance
        , ("reltol", C.toValue (1e-8 :: Double)) -- rel. tolerance
        ]
      i = C.integratorGridWith "I" "cvodes" dae 0 (tf / fromIntegral numNodes) iopts

  -- Variables for the states at each shooting node
  xx <- MX.symMat"X" nX (numNodes + 1)

  -- Formulate the root finding problem
  let node k = xx !. (all_, fromIntegral k)
      shoot k = Function.callSymbolic i (Map.fromList [("x0", node k)]) Map.! "xf" - node (k + 1)
      g = [xx !. (upto 2, 0) - MX.new [0, 1 :: Double]] -- states fixed, costates free at initial time
        ++ map shoot [0 .. numNodes - 1]
        ++ [xx !. (from 2, fromIntegral numNodes) - MX.new [0, 0 :: Double]] -- costates fixed, states free at final time

  -- Terminal constraints: lam = 0
  let rfp = Map.fromList [("x", C.vec xx), ("g", C.vcat g)]

  -- Select a solver for the root-finding problem
  let solverName = "nlpsol"
  -- let solverName = "newton"
  -- let solverName = "kinsol"

  -- Solver options
  let opts = case solverName of
        "nlpsol" -> Map.fromList [("nlpsol", C.toValue "ipopt"), ("nlpsol_options", C.toValue (Map.fromList [("ipopt.hessian_approximation", "limited-memory")]))]
        "newton" -> Map.fromList [("linear_solver", C.toValue "csparse")]
        "kinsol" -> Map.fromList [("linear_solver_type", C.toValue "user_defined"), ("linear_solver", C.toValue "csparse"), ("max_newton_step", C.toValue (1000 :: Int))]
        _ -> Map.empty

  -- Allocate a solver
  let solver = C.rootfinderWith "solver" solverName rfp opts

  -- Solve the problem
  resR <- C.orThrow (Function.call solver (Map.fromList [("x0", 0 :: DM)]))
  let xSol = resR Map.! "x"
  print xSol

  -- Time grid for visualization
  let tgrid = DM.nonzeros (C.linspace (0 :: DM) (DM.new tf) 100)

  -- Simulator to get optimal state and control trajectories
  let simulator = C.integratorGrid "simulator" "cvodes" dae 0 tgrid

  -- Simulate to get the trajectories
  res <- C.orThrow (Function.call simulator (Map.fromList [("x0", xSol ! range 0 4)]))
  let sol = res Map.! "xf" :: DM

  -- Calculate the optimal control
  let [uOptSim] = C.apply uFcn [sol]

  -- Print the results
  putStrLn ("y trajectory: " ++ show (sol !. (1, all_)))
  putStrLn ("u trajectory: " ++ show uOptSim)
  print (sol !. (0, all_))
