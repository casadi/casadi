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
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi ((!), DM)

main :: IO ()
main = do
  -- Declare variables
  x <- SX.symVec"x" 2

  -- Form the NLP
  let f = (x ! 0) ** 2 + (x ! 1) ** 2 -- objective
      g = x ! 0 + x ! 1 - 10 -- constraint
      nlp = Map.fromList [("x", x), ("f", f), ("g", g)]

  -- Pick an NLP solver
  let mySolver = "ipopt"
  -- let mySolver = "worhp"
  -- let mySolver = "sqpmethod"

  -- Solver options
  let opts
        | mySolver == "sqpmethod" =
            Map.fromList [("qpsol", C.toValue "qpoases"), ("qpsol_options", C.toValue (Map.fromList [("printLevel", "none")]))]
        | otherwise = Map.empty

  -- Allocate a solver
  let solver = C.nlpsolWith "solver" mySolver nlp opts

  -- Solve the NLP
  sol <- C.orThrow (Function.call solver (Map.fromList [("lbg", 0 :: DM)]))

  -- Print solution
  putStrLn "-----"
  putStrLn ("objective at solution =  " ++ show (sol Map.! "f"))
  putStrLn ("primal solution =  " ++ show (sol Map.! "x"))
  putStrLn ("dual solution (x) =  " ++ show (sol Map.! "lam_x"))
  putStrLn ("dual solution (g) =  " ++ show (sol Map.! "lam_g"))
