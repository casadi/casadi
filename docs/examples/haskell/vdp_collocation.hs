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
import Casadi (DM, MX, (!), range)

inf :: Double
inf = 1 / 0

-- numpy.poly1d stand-ins: coefficients, highest power first
polymul :: [Double] -> [Double] -> [Double]
polymul a b = [sum [a !! i * b !! (k - i) | i <- [0 .. k], i < length a, k - i < length b] | k <- [0 .. length a + length b - 2]]

polyval :: [Double] -> Double -> Double
polyval p x = foldl (\acc c -> acc * x + c) 0 p

polyder :: [Double] -> [Double]
polyder p = zipWith (*) (init p) (map fromIntegral [n, n - 1 .. 1]) where n = length p - 1

polyint :: [Double] -> [Double]
polyint p = zipWith (/) p (map fromIntegral [n, n - 1 .. 1]) ++ [0] where n = length p

main :: IO ()
main = do
  -- Degree of interpolating polynomial
  let d = 3

  -- Choose collocation points
  let tauRoot = 0 : C.collocationPointsWith d "radau"

  -- Construct polynomial basis: Lagrange polynomials at the collocation points
  let basis j = foldl polymul [1]
        [[1 / den, -tauRoot !! r / den] | r <- [0 .. d], r /= j, let den = tauRoot !! j - tauRoot !! r]
      -- Coefficients of the continuity equation: the polynomial at the final time
      dd = [polyval (basis j) 1 | j <- [0 .. d]]
      -- Coefficients of the collocation equation: the time derivative at all collocation points
      c = [[polyval (polyder (basis j)) (tauRoot !! r) | r <- [0 .. d]] | j <- [0 .. d]]
      -- Coefficients of the quadrature function: the integral over the element
      ff = [polyval (polyint (basis j)) 1 | j <- [0 .. d]]

  -- Control discretization
  let nk = 20

  -- End time
  let tf = 10

  -- Size of the finite elements
  let h = tf / fromIntegral nk

  -- All collocation time points
  let tGrid k j = h * (fromIntegral k + tauRoot !! j)

  -- Declare variables (use scalar graph)
  t <- SX.sym "t" -- time
  u <- SX.sym "u" -- control
  x <- SX.symVec"x" 2 -- state

  -- ODE rhs function and quadratures
  let xdot = C.vcat [(1 - x ! 1 * x ! 1) * x ! 0 - x ! 1 + u, x ! 0]
      qdot = x ! 0 * x ! 0 + x ! 1 * x ! 1 + u * u
      f = Function.new "f" [t, x, u] [xdot, qdot]

  -- Control bounds
  let uMin = -0.75
      uMax = 1
      uInit = 0

  -- State bounds and initial guess
  let xMin = [-inf, -inf]
      xMax = [inf, inf]
      xiMin = [0, 1]
      xiMax = [0, 1]
      xfMin = [0, 0]
      xfMax = [0, 0]
      xInit = [0, 0]

  -- Dimensions
  let nx = 2
      nu = 1

  -- Layout of the NLP variable vector: per finite element the collocated states, then the
  -- parametrized control; the state at end time last
  let stride = (d + 1) * nx + nu
      ix k j = k * stride + j * nx
      iu k = k * stride + (d + 1) * nx
      nv = nk * stride + nx

  -- NLP variable vector
  v <- MX.symVec"V" nv

  -- Get collocated states and parametrized control
  let xs k j = v ! range (ix k j) (ix k j + nx)
      us k = v ! range (iu k) (iu k + nu)

  -- All variables with bounds and initial guess
  let element k = concat [if k == 0 && j == 0 then xiMin else xMin | j <- [0 .. d]] ++ [uMin]
      elementUb k = concat [if k == 0 && j == 0 then xiMax else xMax | j <- [0 .. d]] ++ [uMax]
      varsLb = concatMap element [0 .. nk - 1] ++ xfMin
      varsUb = concatMap elementUb [0 .. nk - 1] ++ xfMax
      varsInit = concat (replicate nk (concat (replicate (d + 1) xInit) ++ [uInit])) ++ xInit

  -- For all finite elements and collocation points: collocation equations and objective terms
  let colloc k j =
        let xpJk = sum [MX.new (c !! r !! j) * xs k r | r <- [0 .. d]] -- state derivative at the collocation point
            [fk, qk] = C.apply f [MX.new (tGrid k j), xs k j, us k]
        in (MX.new h * fk - xpJk, MX.new (ff !! j) * qk * MX.new h)
      -- State at the end of the finite element, continuity equation
      continuity k = xs (k + 1) 0 - sum [MX.new (dd !! r) * xs k r | r <- [0 .. d]]
      perElement k = let cs = [colloc k j | j <- [1 .. d]] in (map fst cs ++ [continuity k], sum (map snd cs))
      elements = map perElement [0 .. nk - 1]
      g = C.vcat (concatMap fst elements)
      jj = sum (map snd elements)
      ng = nk * (d + 1) * nx

  -- NLP
  let nlp = Map.fromList [("x", v), ("f", jj), ("g", g)]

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
  let vOpt = DM.nonzeros (res Map.! "x")

  -- Get values at the beginning of each finite element
  let at k0 = [vOpt !! (k0 + k * stride) | k <- [0 .. nk], k0 + k * stride < nv]
  putStrLn ("x[0] trajectory: " ++ show (at 0))
  putStrLn ("x[1] trajectory: " ++ show (at 1))
  putStrLn ("u trajectory: " ++ show (take nk (at ((d + 1) * nx))))
