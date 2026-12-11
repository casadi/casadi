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
import Casadi (DM, MX, (!.), all_)
import Control.Monad (foldM, forM)

inf :: Double
inf = 1 / 0

-- Polynomials with coefficients in decreasing powers, like numpy's poly1d
polyMul :: [Double] -> [Double] -> [Double]
polyMul a b = [sum [a !! i * b !! (k - i) | i <- [0 .. k], i < length a, k - i < length b] | k <- [0 .. length a + length b - 2]]

polyEval :: [Double] -> Double -> Double
polyEval p x = foldl (\acc c -> acc * x + c) 0 p

polyDer :: [Double] -> [Double]
polyDer p = zipWith (*) (init p) (map fromIntegral [length p - 1, length p - 2 .. 1 :: Int])

polyInt :: [Double] -> [Double]
polyInt p = zipWith (/) p (map fromIntegral [length p, length p - 1 .. 1 :: Int]) ++ [0]

-- One control interval: its variables, bounds, guesses, constraints and cost
data Interval = Interval {vars :: [MX], lbw, ubw, w0 :: [Double], gs :: [MX], cost :: MX, uk, xEnd :: MX}

main :: IO ()
main = do
  -- Degree of interpolating polynomial
  let d = 3

  -- Get collocation points
  let tauRoot = 0 : C.collocationPointsWith d "legendre"

  -- Lagrange polynomials of the basis, one per collocation point
  let basis j = foldl polyMul [1] [[1 / s, -(tauRoot !! r) / s] | r <- [0 .. d], r /= j, let s = tauRoot !! j - tauRoot !! r]
      -- Coefficients of the collocation equation
      c = [[polyEval (polyDer (basis j)) (tauRoot !! r) | r <- [0 .. d]] | j <- [0 .. d]]
      -- Coefficients of the continuity equation
      dd = [polyEval (basis j) 1 | j <- [0 .. d]]
      -- Coefficients of the quadrature function
      b = [polyEval (polyInt (basis j)) 1 | j <- [0 .. d]]

  -- Time horizon
  let tf = 10

  -- Declare model variables
  x1 <- SX.sym "x1"
  x2 <- SX.sym "x2"
  u <- SX.sym "u"
  let x = C.vcat [x1, x2]

  -- Model equations
  let xdot = C.vcat [(1 - x2 ** 2) * x1 - x2 + u, x1]

  -- Objective term
  let l = x1 ** 2 + x2 ** 2 + u ** 2

  -- Continuous time dynamics
  let f = Function.named "f" [x, u] [xdot, l] ["x", "u"] ["xdot", "L"]

  -- Control discretization
  let n = 20 :: Int -- number of control intervals
      h = tf / fromIntegral n

  -- "Lift" initial conditions
  x0 <- MX.symVec"X0" 2

  -- Formulate the NLP
  let interval xk k = do
        -- New NLP variable for the control
        ukk <- MX.sym ("U_" ++ show k)
        -- State at collocation points
        xc <- forM [0 .. d - 1] $ \j -> MX.symVec ("X_" ++ show k ++ "_" ++ show j) 2
        -- Collocation equations and quadrature contributions
        let colloc j =
              let xp = MX.new (c !! 0 !! j) * xk + sum [MX.new (c !! (r + 1) !! j) * xc !! r | r <- [0 .. d - 1]]
                  [fj, qj] = C.apply f [xc !! (j - 1), ukk]
              in (MX.new h * fj - xp, MX.new (b !! j * h) * qj)
            (eqs, qs) = unzip (map colloc [1 .. d])
            xkEnd = MX.new (dd !! 0) * xk + sum [MX.new (dd !! j) * xc !! (j - 1) | j <- [1 .. d]]
        -- New NLP variable for state at end of interval
        xNext <- MX.symVec ("X_" ++ show (k + 1)) 2
        pure (xNext, Interval
          { vars = ukk : xc ++ [xNext]
          , lbw = -1 : concat (replicate (d + 1) [-0.25, -inf])
          , ubw = 1 : concat (replicate (d + 1) [inf, inf])
          , w0 = 0 : concat (replicate (d + 1) [0, 0])
          , gs = eqs ++ [xkEnd - xNext] -- equality constraints
          , cost = sum qs
          , uk = ukk
          , xEnd = xNext })
      step (xk, ivs) k = do
        (xNext, iv) <- interval xk k
        pure (xNext, ivs ++ [iv])
  (_, ivs) <- foldM step (x0, []) [0 .. n - 1]

  -- Concatenate vectors
  let w = C.vcat (x0 : concatMap vars ivs) :: MX
      g = C.vcat (concatMap gs ivs) :: MX
      xPlot = C.hcat (x0 : map xEnd ivs) :: MX
      uPlot = C.hcat (map uk ivs) :: MX
      jj = sum (map cost ivs)
      nOf = length . concatMap gs

  -- Create an NLP solver
  let prob = Map.fromList [("f", jj), ("x", w), ("g", g)]
      solver = C.nlpsol "solver" "ipopt" prob

  -- Function to get x and u trajectories from w
  let trajectories = Function.named "trajectories" [w] [xPlot, uPlot] ["w"] ["x", "u"]

  -- Solve the NLP
  sol <- C.orThrow $ Function.call solver $ Map.fromList
    [ ("x0", DM.new ([0, 1] ++ concatMap w0 ivs)), ("lbx", DM.new ([0, 1] ++ concatMap lbw ivs))
    , ("ubx", DM.new ([0, 1] ++ concatMap ubw ivs)), ("lbg", DM.new (replicate (2 * nOf ivs) (0 :: Double)))
    , ("ubg", DM.new (replicate (2 * nOf ivs) (0 :: Double))) ]
  let [xOpt, uOpt] = C.apply trajectories [sol Map.! "x" :: DM]

  -- Print the result
  let tgrid = [tf * fromIntegral k / fromIntegral n | k <- [0 .. n]]
  putStrLn ("optimal cost: " ++ show (sol Map.! "f"))
  putStrLn ("t:  " ++ show tgrid)
  putStrLn ("x1: " ++ show (xOpt !. (0, all_)))
  putStrLn ("x2: " ++ show (xOpt !. (1, all_)))
  putStrLn ("u:  " ++ show uOpt)
