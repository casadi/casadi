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
import Casadi (DM, SX, (!), range)

inf :: Double
inf = 1 / 0

main :: IO ()
main = do
  let nk = 20 -- Control discretization
      tf = 10 -- End time

  -- Declare variables (use scalar graph)
  t <- SX.sym "t" -- time
  u <- SX.sym "u" -- control

  -- casadi.tools structures are not available: the state vector is laid out by hand
  -- states = [x (2), L (1)]
  states <- SX.symVec"states" 3
  let x = states ! range 0 2 --  vdp oscillator states
      l = states ! 2 --  helper state: Langrange integrand

  -- Create the right hand side
  let rhs = C.vcat
        [ (1 - x ! 1 * x ! 1) * x ! 0 - x ! 1 + u
        , x ! 0
        , x ! 0 * x ! 0 + x ! 1 * x ! 1 + u * u
        ]

  -- ODE right hand side function
  let f = Function.new "f" [t, states, u] [rhs]

  -- Objective function (meyer term)
  let m = Function.new "m" [t, states, u] [l]

  -- Control bounds
  let uMin = -0.75
      uMax = 1
      uInit = 0

  -- State bounds and initial guess
  let xMin = [-inf, -inf, -inf]
      xMax = [inf, inf, inf]
      xiMin = [0, 1, 0]
      xiMax = [0, 1, 0]
      xfMin = [0, 0, -inf]
      xfMax = [0, 0, inf]
      xInit = [0, 0, 0]

  -- Dimensions
  let nx = 3
      nu = 1

  -- Choose collocation points
  let tauRoot = 0 : C.collocationPointsWith 3 "radau"

  -- Degree of interpolating polynomial
  let d = length tauRoot - 1

  -- Size of the finite elements
  let h = tf / fromIntegral nk

  -- Dimensionless time inside one control interval
  tau <- SX.sym "tau"

  -- All collocation time points
  let tGrid k j = h * (fromIntegral k + tauRoot !! j)

  -- Construct Lagrange polynomials to get the polynomial basis at the collocation point
  let lp j = product [(tau - SX.new (tauRoot !! r)) / SX.new (tauRoot !! j - tauRoot !! r) | r <- [0 .. d], r /= j] :: SX
      eval1 fn z = DM.toDouble (head (C.apply fn [DM.new (z :: Double)]))
      -- Evaluate the polynomial at the final time to get the coefficients of the continuity equation
      dd = [eval1 (Function.new "lfcn" [tau] [lp j]) 1 | j <- [0 .. d]]
      -- Evaluate the time derivative of the polynomial at all collocation points to get the coefficients of the continuity equation
      c = [let tfcn = Function.new "tfcn" [tau] [C.tangent (lp j) tau] in [eval1 tfcn (tauRoot !! r) | r <- [0 .. d]] | j <- [0 .. d]]

  -- NLP variables, in the order of the casadi.tools structure
  --   struct_symMX([(entry("X",repeat=[nk+1,d+1],struct=states), entry("U",repeat=[nk],shape=nu))])
  -- which interleaves X[k,:] and U[k]
  let stride = (d + 1) * nx + nu
      nv = (nk + 1) * (d + 1) * nx + nk * nu
      ix k j = k * stride + j * nx
      iu k = k * stride + (d + 1) * nx
  vv <- MX.symVec"V" nv
  let vx k j = vv ! range (ix k j) (ix k j + nx)
      vu k = vv ! range (iu k) (iu k + nu)

  -- Bounds and initial guess per variable, states then controls, in the layout above
  let stateBound lo k j
        | k == 0 && j == 0 = if lo then xiMin else xiMax -- State at initial time
        | k == nk && j == 0 = if lo then xfMin else xfMax -- State at end time
        | otherwise = if lo then xMin else xMax
      layout st uu = concat [concat [st k j | j <- [0 .. d]] ++ (if k < nk then uu else []) | k <- [0 .. nk]]
      varsLb = layout (stateBound True) [uMin]
      varsUb = layout (stateBound False) [uMax]
      varsInit = layout (\_ _ -> xInit) [uInit]

  -- For all finite elements: collocation equations, then the continuity equation
  let colloc k j =
        let xpJk = sum [MX.new (c !! r !! j) * vx k r | r <- [0 .. d]] -- state derivative at the collocation point
            [fk] = C.apply f [MX.new (tGrid k j), vx k j, vu k]
        in MX.new h * fk - xpJk
      continuity k = vx (k + 1) 0 - sum [MX.new (dd !! r) * vx k r | r <- [0 .. d]]
      g = C.vcat (concat [[colloc k j | j <- [1 .. d]] ++ [continuity k] | k <- [0 .. nk - 1]])
      ng = nk * (d + 1) * nx

  -- Objective function
  let [obj] = C.apply m [MX.new (tGrid (nk - 1) d), vx nk 0, vu (nk - 1)]

  -- NLP
  let nlp = Map.fromList [("x", vv), ("f", obj), ("g", g)]

  -- ----
  -- SOLVE THE NLP
  -- ----

  -- Set options
  let opts = Map.fromList
        [ ("expand", C.toValue True)
        --, ("ipopt.max_iter", C.toValue (4 :: Int))
        , ("ipopt.linear_solver", C.toValue "ma27")
        ]

  -- Allocate an NLP solver
  let solver = C.nlpsolWith "solver" "ipopt" nlp opts

  -- Initial condition, bounds on x, bounds on g
  let arg = Map.fromList
        [ ("x0", DM.new varsInit)
        , ("lbx", DM.new varsLb)
        , ("ubx", DM.new varsUb)
        , ("lbg", DM.new (replicate ng 0 :: [Double]))
        , ("ubg", DM.new (replicate ng 0 :: [Double]))
        ]

  -- Solve the problem
  res <- C.orThrow (Function.call solver arg)

  -- Print the optimal cost
  putStrLn ("optimal cost:  " ++ show (DM.toDouble (res Map.! "f" :: DM)))

  -- Retrieve the solution
  let opt = DM.nonzeros (res Map.! "x")

  -- Get values at the beginning of each finite element
  putStrLn ("x[0] trajectory: " ++ show [opt !! ix k 0 | k <- [0 .. nk]])
  putStrLn ("x[1] trajectory: " ++ show [opt !! (ix k 0 + 1) | k <- [0 .. nk]])
  putStrLn ("L trajectory: " ++ show [opt !! (ix k 0 + 2) | k <- [0 .. nk]])
  putStrLn ("u trajectory: " ++ show [opt !! iu k | k <- [0 .. nk - 1]])
