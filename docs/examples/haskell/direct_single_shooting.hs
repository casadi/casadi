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
import Casadi (DM, MX, (!))
import Control.Monad (foldM)

inf :: Double
inf = 1 / 0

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

  -- Formulate the NLP: per interval a control, the cost, the state constraint
  let interval (xk, us, j, g) k = do
        -- New NLP variable for the control
        uk <- MX.sym ("U_" ++ show k)
        -- Integrate till the end of the interval
        let fkk = Function.callSymbolic bigF (Map.fromList [("x0", xk), ("p", uk)])
            xNext = fkk Map.! "xf"
        pure (xNext, us ++ [uk], j + fkk Map.! "qf", g ++ [xNext ! 0])
  (_, w, j, g) <- foldM interval (MX.new [0, 1 :: Double], [], 0 :: MX, []) [0 .. n - 1]

  -- Create an NLP solver
  let prob = Map.fromList [("f", j), ("x", C.vcat w), ("g", C.vcat g)]
      solver = C.nlpsol "solver" "ipopt" prob

  -- Solve the NLP
  sol <- C.orThrow $ Function.call solver $ Map.fromList
    [ ("x0", DM.new (replicate n 0 :: [Double])), ("lbx", DM.new (replicate n (-1) :: [Double]))
    , ("ubx", DM.new (replicate n 1 :: [Double])), ("lbg", DM.new (replicate n (-0.25) :: [Double]))
    , ("ubg", DM.new (replicate n inf)) ]
  let uOpt = sol Map.! "x" :: DM

  -- Print the solution: simulate with the optimal controls
  let simulate xk k = do
        r <- C.orThrow (Function.call bigF (Map.fromList [("x0", xk), ("p", uOpt ! k)]))
        pure (r Map.! "xf")
  xOpt <- scanM simulate (DM.new [0, 1 :: Double]) (map fromIntegral [0 .. n - 1])
  let x1Opt = C.vcat (map (! 0) xOpt) :: DM
      x2Opt = C.vcat (map (! 1) xOpt) :: DM
      tgrid = [tf / fromIntegral n * fromIntegral k | k <- [0 .. n]]
  putStrLn ("optimal cost: " ++ show (sol Map.! "f"))
  putStrLn ("t:  " ++ show tgrid)
  putStrLn ("x1: " ++ show x1Opt)
  putStrLn ("x2: " ++ show x2Opt)
  putStrLn ("u:  " ++ show uOpt)

-- The states visited from x0: x0 and each result of step
scanM :: Monad m => (a -> b -> m a) -> a -> [b] -> m [a]
scanM _ a [] = pure [a]
scanM step a (b : bs) = (a :) <$> (step a b >>= \a' -> scanM step a' bs)
