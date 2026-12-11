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
-- Solve the Rosenbrock problem, formulated as the NLP:
--   minimize     x^2 + 100*z^2
--   subject to   z + (1-x)^2 - y == 0

import qualified Casadi as C
import qualified Casadi.SX as SX
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Text.Printf (printf)

main :: IO ()
main = do
  -- Declare variables
  x <- SX.sym "x"
  y <- SX.sym "y"
  z <- SX.sym "z"

  -- Formulate the NLP
  let f = x ** 2 + 100 * z ** 2
      g = z + (1 - x) ** 2 - y
      nlp = Map.fromList [("x", C.vcat [x, y, z]), ("f", f), ("g", g)]

  -- Create an NLP solver
  let solver = C.nlpsol "solver" "ipopt" nlp

  -- Solve the Rosenbrock problem
  res <- C.orThrow $
    Function.call solver (Map.fromList [("x0", DM.new [2.5, 3, 0.75 :: Double]), ("ubg", 0), ("lbg", 0)])

  -- Print solution
  putStrLn ""
  printf "%50s %s\n" "Optimal cost:" (show (res Map.! "f" :: DM.DM))
  printf "%50s %s\n" "Primal solution:" (show (res Map.! "x"))
  printf "%50s %s\n" "Dual solution (simple bounds):" (show (res Map.! "lam_x"))
  printf "%50s %s\n" "Dual solution (nonlinear bounds):" (show (res Map.! "lam_g"))
