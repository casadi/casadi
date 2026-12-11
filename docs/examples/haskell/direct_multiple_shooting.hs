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
import qualified Casadi.MX as MX
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi (DM, MX)
import Control.Monad (foldM)

inf :: Double
inf = 1 / 0

-- One control interval of the NLP
data Interval = Interval {uk :: MX, xEnd :: MX, cost :: MX, gap :: MX}

main :: IO ()
main = do
  let tf = 10 -- Time horizon
      n = 20 :: Int -- number of control intervals

  -- Declare model variables
  x1 <- MX.sym "x1"
  x2 <- MX.sym "x2"
  u <- MX.sym "u"
  let x = C.vcat [x1, x2]

  -- Model equations
  let xdot = C.vcat [(1 - x2 ** 2) * x1 - x2 + u, x1]

  -- Objective term
  let l = x1 ** 2 + x2 ** 2 + u ** 2

  -- Formulate discrete time dynamics: fixed step Runge-Kutta 4 integrator
  -- (CVODES from the SUNDIALS suite: C.integratorGrid "F" "cvodes" dae 0 (tf / n))
  let m = 4 :: Int -- RK4 steps per interval
      dt = tf / fromIntegral n / fromIntegral m
      f = Function.new "f" [x, u] [xdot, l]
  x0 <- MX.symVec"X0" 2
  uu <- MX.sym "U"
  let rk4 (xx, q) _ =
        let [k1, k1q] = C.apply f [xx, uu]
            [k2, k2q] = C.apply f [xx + dt / 2 * k1, uu]
            [k3, k3q] = C.apply f [xx + dt / 2 * k2, uu]
            [k4, k4q] = C.apply f [xx + dt * k3, uu]
        in (xx + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4), q + dt / 6 * (k1q + 2 * k2q + 2 * k3q + k4q))
      (xf, qf) = foldl rk4 (x0, 0) [1 .. m]
      bigF = Function.named "F" [x0, uu] [xf, qf] ["x0", "p"] ["xf", "qf"]

  -- Evaluate at a test point
  fk <- C.orThrow (Function.call bigF (Map.fromList [("x0", DM.new [0.2, 0.3 :: Double]), ("p", 0.4)]))
  print (fk Map.! "xf")
  print (fk Map.! "qf")

  -- "Lift" initial conditions
  xs0 <- MX.symVec"X0" 2

  -- Formulate the NLP
  let interval (xk, acc) k = do
        -- New NLP variable for the control
        ukk <- MX.sym ("U_" ++ show k)
        -- Integrate till the end of the interval
        let fkk = Function.callSymbolic bigF (Map.fromList [("x0", xk), ("p", ukk)])
        -- New NLP variable for state at end of interval
        xNext <- MX.symVec ("X_" ++ show (k + 1)) 2
        pure (xNext, acc ++ [Interval ukk xNext (fkk Map.! "qf") (fkk Map.! "xf" - xNext)])
  (_, ivs) <- foldM interval (xs0, []) [0 .. n - 1]

  let w = xs0 : concatMap (\iv -> [uk iv, xEnd iv]) ivs
      w0 = [0, 1] ++ concat (replicate n [0, 0, 0])
      lbw = [0, 1] ++ concat (replicate n [-1, -0.25, -inf])
      ubw = [0, 1] ++ concat (replicate n [1, inf, inf])
      j = sum (map cost ivs)
      g = map gap ivs
      lbg = replicate (2 * n) 0
      ubg = replicate (2 * n) 0

  -- Create an NLP solver
  let prob = Map.fromList [("f", j), ("x", C.vcat w), ("g", C.vcat g)]
      solver = C.nlpsol "solver" "ipopt" prob

  -- Solve the NLP
  sol <- C.orThrow $ Function.call solver $ Map.fromList
    [("x0", DM.new w0), ("lbx", DM.new lbw), ("ubx", DM.new ubw), ("lbg", DM.new lbg), ("ubg", DM.new ubg)]
  let wOpt = DM.nonzeros (sol Map.! "x" :: DM)

  -- Print the solution
  let every k xs = case drop k xs of
        [] -> []
        (y : ys) -> y : every 2 ys
      tgrid = [tf / fromIntegral n * fromIntegral k | k <- [0 .. n]]
  putStrLn ("optimal cost: " ++ show (sol Map.! "f"))
  putStrLn ("t:  " ++ show tgrid)
  putStrLn ("x1: " ++ show (every 0 wOpt))
  putStrLn ("x2: " ++ show (every 1 wOpt))
  putStrLn ("u:  " ++ show (every 2 wOpt))
