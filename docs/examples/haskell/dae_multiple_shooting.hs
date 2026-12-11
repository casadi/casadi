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
--
-- Solves the following optimal control problem (OCP) in differential-algebraic
-- equations (DAE)
--
-- minimize     integral_{t=0}^{10} x0^2 + x1^2 + u^2  dt
-- x0,x1,z,u
--
-- subject to   dot(x0) == z*x0-x1+u     \
--              dot(x1) == x0             }  for 0 <= t <= 10
--                    0 == x1^2 + z - 1  /
--              x0(t=0) == 0
--              x1(t=0) == 1
--              x0(t=10) == 0
--              x1(t=10) == 0
--              -0.75 <= u <= 1  for 0 <= t <= 10
--
-- The method used is direct multiple shooting.
--
-- Joel Andersson, 2015

import qualified Casadi as C
import qualified Casadi.SX as SX
import qualified Casadi.MX as MX
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi (DM, MX, (!), stride)
import Control.Monad (foldM)

inf :: Double
inf = 1 / 0

main :: IO ()
main = do
  -- Declare variables
  x0 <- SX.sym "x0"
  x1 <- SX.sym "x1"
  let x = C.vcat [x0, x1] -- Differential states
  z <- SX.sym "z" -- Algebraic variable
  u <- SX.sym "u" -- Control

  -- Differential equation
  let fX = C.vcat [z * x0 - x1 + u, x0]

  -- Algebraic equation
  let fZ = x1 ** 2 + z - 1

  -- Lagrange cost term (quadrature)
  let fQ = x0 ** 2 + x1 ** 2 + u ** 2

  -- Create an integrator
  let dae = Map.fromList [("x", x), ("z", z), ("p", u), ("ode", fX), ("alg", fZ), ("quad", fQ)]
      i = C.integratorGrid "I" "idas" dae 0 0.5 -- interval length 0.5s

  -- Number of intervals
  let nk = 20 :: Int

  -- Initial conditions
  xs0 <- MX.symVec"X0" 2

  -- Loop over all intervals: local control, integrator call, "lifted" state
  let interval (xk, w, gg, j) k = do
        uk <- MX.sym ("U" ++ show k)
        let ik = Function.callSymbolic i (Map.fromList [("x0", xk), ("p", uk)])
        xNext <- MX.symVec ("X" ++ show (k + 1)) 2
        pure (xNext, w ++ [uk, xNext], gg ++ [ik Map.! "xf" - xNext], j + ik Map.! "qf")
  (_, w, gg, j) <- foldM interval (xs0, [xs0], [], 0 :: MX) [0 .. nk - 1]
  let lbw = [0, 1] ++ concat (replicate nk [-0.75, -inf, -inf])
      ubw = [0, 1] ++ concat (replicate nk [1, inf, inf])

  -- Allocate an NLP solver
  let nlp = Map.fromList [("x", C.vcat w), ("f", j), ("g", C.vcat gg)]
      opts = Map.fromList [("ipopt.linear_solver", C.toValue "ma27")]
      solver = C.nlpsolWith "solver" "ipopt" nlp opts

  -- Pass bounds, initial guess and solve NLP
  sol <- C.orThrow $ Function.call solver $ Map.fromList
    [ ("lbx", DM.new lbw) -- Lower variable bound
    , ("ubx", DM.new ubw) -- Upper variable bound
    , ("lbg", 0) -- Lower constraint bound
    , ("ubg", 0) -- Upper constraint bound
    , ("x0", 0) ] -- Initial guess

  -- Print the results
  let xOpt = sol Map.! "x"
      every3 k = stride k maxBound 3
  putStrLn ("optimal cost: " ++ show (sol Map.! "f"))
  putStrLn ("t:  " ++ show (C.linspace (0 :: DM) (10 :: DM) (nk + 1) :: DM))
  putStrLn ("x0 trajectory: " ++ show (xOpt ! every3 0))
  putStrLn ("x1 trajectory: " ++ show (xOpt ! every3 1))
  putStrLn ("u trajectory:  " ++ show (xOpt ! every3 2))
