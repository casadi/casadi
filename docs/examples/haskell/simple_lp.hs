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
-- minimize    3x + 4y
-- subject to  x + 2y <= 14
--            3x -  y >= 0
--             x -  y <= 2

import qualified Casadi as C
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Casadi.Sparsity as Sparsity
import qualified Data.Map.Strict as Map

inf :: Double
inf = 1 / 0

main :: IO ()
main = do
  -- Sparsity of the LP linear term
  let aSp = Sparsity.denseWith 3 2

  -- Create solver
  let solver = C.conic "solver" "qpoases" (Map.fromList [("a", aSp)])
  -- let solver = C.conic "solver" "clp" (Map.fromList [("a", aSp)]) -- Use clp

  let g = DM.new [3, 4 :: Double]
      a = DM.new [[1, 2], [3, -1], [1, -1 :: Double]]
      lba = DM.new [-inf, 0, -inf]
      uba = DM.new [14, inf, 2]

  sol <- C.orThrow (Function.call solver (Map.fromList [("g", g), ("a", a), ("lba", lba), ("uba", uba)]))
  print sol
