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
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi (DM, SX)
import Control.Monad (forM_)
import Text.Printf (printf)

-- Numeric evaluation with named inputs and outputs
call :: Function.Function -> [(String, DM)] -> IO (Map.Map String DM)
call f args = C.orThrow (Function.call f (Map.fromList args))

-- Integrate the DAE with each integrator and compare sensitivities
testIntegrators :: [String] -> Map.Map String SX -> Double -> DM -> DM -> IO ()
testIntegrators integrators dae tf x0 u0 =
  forM_ integrators $ \myIntegrator -> do
    putStrLn "========"
    putStrLn ("Integrator:  " ++ myIntegrator)
    putStrLn "========"

    -- Integrator options
    let opts = if myIntegrator == "collocation" then Map.fromList [("rootfinder", C.toValue "kinsol")] else Map.empty

    -- Integrator
    let i = C.integratorGridWith "I" myIntegrator dae 0 tf opts

    -- Integrate to get results
    res <- call i [("x0", x0), ("p", u0)]
    let xf = res Map.! "xf"
        qf = res Map.! "qf"
    printf "%50s xf  =  %s , qf  =  %s\n" "Unperturbed solution:" (show xf) (show qf)

    -- Perturb solution to get a finite difference approximation
    let h = 0.001
    resP <- call i [("x0", x0), ("p", u0 + h)]
    let fdXf = (resP Map.! "xf" - xf) / h
        fdQf = (resP Map.! "qf" - qf) / h
    printf "%50s d(xf)/d(p) =  %s , d(qf)/d(p) =  %s\n" "Finite difference approximation:" (show fdXf) (show fdQf)

    -- Calculate once, forward
    let iFwd = Function.factory i "I_fwd" ["x0", "z0", "p", "fwd:p"] ["fwd:xf", "fwd:qf"]
    resF <- call iFwd [("x0", x0), ("p", u0), ("fwd_p", 1)]
    printf "%50s d(xf)/d(p) =  %s , d(qf)/d(p) =  %s\n" "Forward sensitivities:" (show (resF Map.! "fwd_xf")) (show (resF Map.! "fwd_qf"))

    -- Calculate once, adjoint
    let iAdj = Function.factory i "I_adj" ["x0", "z0", "p", "adj:qf"] ["adj:x0", "adj:p"]
    resA <- call iAdj [("x0", x0), ("p", u0), ("adj_qf", 1)]
    let adjX0 = resA Map.! "adj_x0"
        adjP = resA Map.! "adj_p"
    printf "%50s d(qf)/d(x0) =  %s , d(qf)/d(p) =  %s\n" "Adjoint sensitivities:" (show adjX0) (show adjP)

    -- Perturb adjoint solution to get a finite difference approximation of the second order sensitivities
    resAP <- call iAdj [("x0", x0), ("p", u0 + h), ("adj_qf", 1)]
    let fdAdjX0 = (resAP Map.! "adj_x0" - adjX0) / h
        fdAdjP = (resAP Map.! "adj_p" - adjP) / h
    printf "%50s d2(qf)/d(x0)d(p) =  %s , d2(qf)/d(p)d(p) =  %s\n" "FD of adjoint sensitivities:" (show fdAdjX0) (show fdAdjP)

    -- Forward over adjoint to get the second order sensitivities
    let iFoa = Function.factory iAdj "I_foa" ["x0", "z0", "p", "adj_qf", "fwd:p"] ["fwd:adj_x0", "fwd:adj_p"]
    resFoa <- call iFoa [("x0", x0), ("p", u0), ("adj_qf", 1), ("fwd_p", 1)]
    printf "%50s d2(qf)/d(x0)d(p) =  %s , d2(qf)/d(p)d(p) =  %s\n" "Forward over adjoint sensitivities:" (show (resFoa Map.! "fwd_adj_x0")) (show (resFoa Map.! "fwd_adj_p"))

    -- Adjoint over adjoint to get the second order sensitivities
    let iAoa = Function.factory iAdj "I_aoa" ["x0", "z0", "p", "adj_qf", "adj:adj_p"] ["adj:x0", "adj:p"]
    resAoa <- call iAoa [("x0", x0), ("p", u0), ("adj_qf", 1), ("adj_adj_p", 1)]
    printf "%50s d2(qf)/d(x0)d(p) =  %s , d2(qf)/d(p)d(p) =  %s\n" "Adjoint over adjoint sensitivities:" (show (resAoa Map.! "adj_x0")) (show (resAoa Map.! "adj_p"))

main :: IO ()
main = do
  putStrLn "Testing sensitivity analysis in CasADi"

  -- All ODE and DAE integrators to be tested
  let daeIntegrators = ["idas", "collocation"]
      odeIntegrators = ["cvodes", "rk", "idas", "collocation"]

  -- rocket example
  putStrLn "******"
  putStrLn "Testing ODE example"
  t <- SX.sym "t" -- Time
  u <- SX.sym "u" -- Parameter
  -- Differential states
  s <- SX.sym "s"
  v <- SX.sym "v"
  m <- SX.sym "m"
  let x = C.vcat [s, v, m]
      alpha = 0.05 -- friction
      beta = 0.1 -- fuel consumption rate
      -- Differential equation
      ode = C.vcat [v, (u - alpha * v * v) / m, -beta * u * u]
      -- Quadrature
      quad = v ** 3 + ((3 - sin t) - u) ** 2
      -- DAE callback function
      dae = Map.fromList [("t", t), ("x", x), ("p", u), ("ode", ode), ("quad", quad)]
  -- Time length, initial position, parameter
  testIntegrators odeIntegrators dae 0.5 (DM.new [0, 0, 1 :: Double]) 0.4

  -- Simple DAE example
  putStrLn "******"
  putStrLn "Testing DAE example"
  xd <- SX.sym "x" -- Differential state
  z <- SX.sym "z" -- Algebraic variable
  ud <- SX.sym "u" -- Parameter
  let odeD = -xd + 0.5 * xd * xd + ud + 0.5 * z -- Differential equation
      alg = z + exp z - 1 + xd -- Algebraic constraint
      quadD = xd * xd + 3 * ud * ud -- Quadrature
      daeD = Map.fromList [("x", xd), ("z", z), ("p", ud), ("ode", odeD), ("alg", alg), ("quad", quadD)]
  -- End time, initial position, parameter
  testIntegrators daeIntegrators daeD 5 1 0.4
