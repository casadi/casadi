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
-- This example demonstrates how NL-files, which can be generated
-- by AMPl or Pyomo, can be imported in CasADi and solved using
-- e.g. the interface to AMPL
--
-- Joel Andersson
-- 2012

import qualified Casadi as C
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Casadi.NlpBuilder as NlpBuilder
import qualified Data.Map.Strict as Map
import Casadi (DM)
import System.Environment (lookupEnv)

main :: IO ()
main = do
  -- Create an NLP instance
  nl <- NlpBuilder.new

  -- Parse an NL-file
  dir <- maybe "../../docs/examples/nl_files" id <$> lookupEnv "CASADI_NL_FILES"
  NlpBuilder.importNlWith nl (dir ++ "/hs107.nl") (Map.fromList [("verbose", C.toValue False)])

  -- NLP solver options
  let opts = Map.fromList
        [ ("expand", C.toValue True)
        -- , ("verbose", C.toValue True)
        -- , ("ipopt", C.toValue (Map.fromList [("max_iter", C.toValue (10 :: Int)), ("linear_solver", C.toValue "ma57")]))
        ]

  -- Create an NLP solver
  let nlpsol = C.nlpsolWith "nlpsol" "ipopt" nl opts

  -- Solve NLP
  lbx <- NlpBuilder.xLb nl
  ubx <- NlpBuilder.xUb nl
  lbg <- NlpBuilder.gLb nl
  ubg <- NlpBuilder.gUb nl
  x0 <- NlpBuilder.xInit nl
  res <- C.orThrow $ Function.call nlpsol $ Map.fromList
    [("lbx", DM.new lbx), ("ubx", DM.new ubx), ("lbg", DM.new lbg), ("ubg", DM.new ubg), ("x0", DM.new x0)]
  putStrLn ("f: " ++ show (res Map.! "f" :: DM))
  putStrLn ("x: " ++ show (res Map.! "x"))
