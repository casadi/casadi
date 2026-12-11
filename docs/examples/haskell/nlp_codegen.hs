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
import Casadi (DM)
import Control.Monad (forM_)
import System.Process (callProcess)

main :: IO ()
main = do
  -- Test problem
  --
  --    min x^2 + y^2
  --    s.t.    x + y - 10 = 0
  --

  -- Optimization variables
  x <- MX.sym "x"
  y <- MX.sym "y"

  -- Objective
  let f = x * x + y * y

  -- Constraints
  let g = x + y - 10

  -- Create an NLP problem structure
  let nlp = Map.fromList [("x", C.vcat [x, y]), ("f", f), ("g", g)]

  -- Pick a compiler
  let compiler = "gcc" -- Linux
  -- let compiler = "clang"  -- OSX
  -- let compiler = "cl.exe" -- Windows

  -- Run this program in an environment that recognised the compiler as command.
  -- On Windows, the suggested way is to run this program from a "x64 Native Tools Command Promt for VS" (Requires Visual C++ components or Build Tools for Visual Studio, available from Visual Studio installer. You also need SDK libraries in order to access stdio and math.)
  let flags = ["-O3"] -- Linux/OSX

  forM_ ["jit", "external"] $ \mode -> do
    solver <-
      if mode == "jit"
        then do
          -- By default, the compiler will be gcc or cl.exe
          let jitOptions = Map.fromList [("flags", C.toValue flags), ("verbose", C.toValue True), ("compiler", C.toValue compiler)]
              options = Map.fromList [("jit", C.toValue True), ("compiler", C.toValue "shell"), ("jit_options", C.toValue jitOptions)]
          -- Create an NLP solver instance
          pure (C.nlpsolWith "solver" "ipopt" nlp options)
        else do
          -- Create an NLP solver instance
          let solver = C.nlpsol "solver" "ipopt" nlp
          -- Generate C code for the NLP functions
          _ <- Function.generateDependencies solver "nlp.c"
          -- On Windows, use other flags
          callProcess compiler (["-fPIC", "-shared"] ++ flags ++ ["nlp.c", "-o", "nlp.so"])
          -- Create a new NLP solver instance from the compiled code
          pure (C.nlpsol "solver" "ipopt" "./nlp.so")

    let arg = Map.fromList [("lbx", -DM.inf), ("ubx", DM.inf), ("lbg", 0), ("ubg", 0), ("x0", 0)] :: Map.Map String DM

    -- Solve the NLP
    res <- C.orThrow (Function.call solver arg)

    -- Print solution
    putStrLn "-----"
    putStrLn ("objective at solution = " ++ show (res Map.! "f"))
    putStrLn ("primal solution = " ++ show (res Map.! "x"))
    putStrLn ("dual solution (x) = " ++ show (res Map.! "lam_x"))
    putStrLn ("dual solution (g) = " ++ show (res Map.! "lam_g"))
