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
-- Solve the hs015 problem, formulated as the NLP:
--
-- minimize     100*(x[1] - x[0]**2)**2 + (1 - x[0])**2
-- subject to   x[0]*x[1] >= 1
--              x[0] + x[1]**2 >= 0
--              x[0] <= 1/2
--
-- David Kiessling, 2026

import qualified Casadi as C
import qualified Casadi.MX as MX
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi ((!))
import Text.Printf (printf)

inf :: Double
inf = 1 / 0

main :: IO ()
main = do
  -- Declare variable x
  x <- MX.symVec"x" 2

  -- Formulate the NLP
  let f = 100 * (x ! 1 - (x ! 0) ** 2) ** 2 + (1 - x ! 0) ** 2
      g = C.modify (MX.zerosWith 2 1) $ \gm -> do
        C.writeAt gm 0 (x ! 0 * x ! 1)
        C.writeAt gm 1 (x ! 0 + (x ! 1) ** 2)
      ubx = DM.new [1 / 2, inf]
      lbg = DM.new [1, 0 :: Double]
      ubg = DM.new [inf, inf]
      nlp = Map.fromList [("x", x), ("f", f), ("g", g)]

  -- Create an NLP solver
  let opts = Map.fromList [("uno", C.toValue (Map.fromList [("preset", "ipopt")]))]
      solver = C.nlpsolWith "solver" "uno" nlp opts

  -- Solve the problem
  res <- C.orThrow $ Function.call solver $ Map.fromList
    [("x0", DM.new [-2, 1 :: Double]), ("ubg", ubg), ("lbg", lbg), ("ubx", ubx)]

  -- Print solution
  putStrLn ""
  printf "%50s  %s\n" "Optimal cost:" (show (res Map.! "f"))
  printf "%50s  %s\n" "Primal solution:" (show (res Map.! "x"))
  printf "%50s  %s\n" "Dual solution (simple bounds):" (show (res Map.! "lam_x"))
  printf "%50s  %s\n" "Dual solution (nonlinear bounds):" (show (res Map.! "lam_g"))
