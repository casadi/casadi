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
-- Lotka-Volerra problem from mintoc.de

import qualified Casadi as C
import qualified Casadi.SX as SX
import qualified Casadi.MX as MX
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi (DM, MX, (!))
import Control.Monad (foldM)

-- One control interval of the NLP
data Interval = Interval {uk :: MX, xEnd :: MX, cost :: MX, gap :: MX}

main :: IO ()
main = do
  let tf = 12 -- Time horizon
      n = 40 :: Int -- number of control intervals

  -- Model parameters
  let c0 = 0.4
      c1 = 0.2

  -- Initial condition for x
  let x0 = [0.5, 0.7]

  -- Bounds on x
  let lbx = [0, 0]
      ubx = [2, 2]

  -- Bounds on u
  let lbu = 0
      ubu = 1

  -- Declare model variables
  x <- SX.symVec"x" 2
  u <- SX.sym "u"

  -- Model equations
  let xdot = C.vcat [x ! 0 - x ! 0 * x ! 1 - c0 * x ! 0 * u, -(x ! 1) + x ! 0 * x ! 1 - c1 * x ! 1 * u]

  -- Objective term
  let l = (x ! 0 - 1) ** 2 + (x ! 1 - 1) ** 2 + 1e-4 * u ** 2

  -- Formulate discrete time dynamics: fixed step Runge-Kutta 4 integrator
  -- (CVODES from the SUNDIALS suite: C.integratorGrid "F" "cvodes" dae 0 (tf / n))
  let m = 4 :: Int -- RK4 steps per interval
      dt = tf / fromIntegral n / fromIntegral m
      f = Function.new "f" [x, u] [xdot, l]
  x0Sym <- MX.symVec"X0" 2
  uSym <- MX.sym "U"
  let rk4 (xs, q) _ =
        let [k1, k1q] = C.apply f [xs, uSym]
            [k2, k2q] = C.apply f [xs + dt / 2 * k1, uSym]
            [k3, k3q] = C.apply f [xs + dt / 2 * k2, uSym]
            [k4, k4q] = C.apply f [xs + dt * k3, uSym]
        in (xs + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4), q + dt / 6 * (k1q + 2 * k2q + 2 * k3q + k4q))
      (xf, qf) = foldl rk4 (x0Sym, 0 :: MX) [1 .. m]
      fDyn = Function.named "F" [x0Sym, uSym] [xf, qf] ["x0", "p"] ["xf", "qf"]

  -- Initial guess for u
  let uStart = replicate n (0 :: DM)

  -- Get a feasible trajectory as an initial guess
  let simulate :: DM -> DM -> IO DM
      simulate xk uk0 = do
        res <- C.orThrow (Function.call fDyn (Map.fromList [("x0", xk), ("p", uk0)]))
        pure (res Map.! "xf")
  xStart <- scanM simulate (DM.new x0) uStart

  -- "Lift" initial conditions
  xs0 <- MX.symVec"X0" 2

  -- Formulate the NLP
  let interval (xk, acc) k = do
        -- New NLP variable for the control
        ukk <- MX.sym ("U_" ++ show k)
        -- Integrate till the end of the interval
        let fk = Function.callSymbolic fDyn (Map.fromList [("x0", xk), ("p", ukk)])
        -- New NLP variable for state at end of interval
        xNext <- MX.symVec ("X_" ++ show (k + 1)) 2
        pure (xNext, acc ++ [Interval ukk xNext (fk Map.! "qf") (fk Map.! "xf" - xNext)])
  (_, ivs) <- foldM interval (xs0, []) [0 .. n - 1]

  -- Concatenate decision variables and constraint terms
  let w = C.vcat (xs0 : concatMap (\iv -> [uk iv, xEnd iv]) ivs) :: MX
      g = C.vcat (map gap ivs) :: MX
      j = sum (map cost ivs)
      w0 = C.vcat (head xStart : concat (zipWith (\uu xx -> [uu, xx]) uStart (tail xStart))) :: DM
      lbw = x0 ++ concat (replicate n (lbu : lbx))
      ubw = x0 ++ concat (replicate n (ubu : ubx))
      discrete = [False, False] ++ concat (replicate n [True, False, False])
      lbg = replicate (2 * n) 0
      ubg = replicate (2 * n) 0

  -- Create an NLP solver
  let nlpProb = Map.fromList [("f", j), ("x", w), ("g", g)]
      nlpSolver = C.nlpsolWith "nlp_solver" "bonmin" nlpProb (Map.fromList [("discrete", C.toValue discrete)])
  -- let nlpSolver = C.nlpsolWith "nlp_solver" "knitro" nlpProb (Map.fromList [("discrete", C.toValue discrete)])
  -- let nlpSolver = C.nlpsol "nlp_solver" "ipopt" nlpProb -- Solve relaxed problem

  -- Print the solution (instead of plotting it)
  let tgrid = [tf / fromIntegral n * fromIntegral k | k <- [0 .. n]]
      every k xs = case drop k xs of
        [] -> []
        (y : ys) -> y : every 2 ys
      plotSol wOpt = do
        let ws = DM.nonzeros wOpt
        putStrLn ("t:  " ++ show tgrid)
        putStrLn ("x0: " ++ show (every 0 ws))
        putStrLn ("x1: " ++ show (every 1 ws))
        putStrLn ("u:  " ++ show (every 2 ws))

  -- Solve the NLP
  sol <- C.orThrow $ Function.call nlpSolver $ Map.fromList
    [("x0", w0), ("lbx", DM.new lbw), ("ubx", DM.new ubw), ("lbg", DM.new lbg), ("ubg", DM.new ubg)]
  Function.stats nlpSolver >>= print
  plotSol (sol Map.! "x")

-- The initial state and the states after each step
scanM :: Monad m => (a -> b -> m a) -> a -> [b] -> m [a]
scanM _ a [] = pure [a]
scanM step a (b : bs) = (a :) <$> (step a b >>= \a' -> scanM step a' bs)
