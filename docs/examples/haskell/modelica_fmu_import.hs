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
import qualified Casadi.DaeBuilder as DaeBuilder
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi (DM)
import Control.Monad (unless, when)
import Data.List (isSuffixOf, dropWhileEnd)
import Data.Char (isSpace)
import System.Directory (doesDirectoryExist, getCurrentDirectory, removeDirectoryRecursive)
import System.Process (callProcess, readProcess)

main :: IO ()
main = do
  -- Consider the following simple Modelica file
  readFile "rocket.mo" >>= putStrLn

  -- Different tools exist to compile Modelica models like these into FMUs.
  -- The following code shows how we could do it using the open-source tool
  -- OpenModelica, here by running a script with its compiler omc,
  -- cf. the OpenModelica User's Guide.
  writeFile "rocket_build.mos" $ unlines
    [ "if not loadFile(\"rocket.mo\") then"
    , "  print(\"Modelica compilation failed: \" + getErrorString());"
    , "  exit(1);"
    , "end if;"
    , "setDebugFlags(\"-disableDirectionalDerivatives\");"
    , "fmu_file := buildModelFMU(rocket, version=\"2.0\", fmuType=\"me\");"
    , "print(\"translateModelFMU warnings:\\n\" + getErrorString() + \"\\n\");"
    , "print(fmu_file);"
    ]
  out <- readProcess "omc" ["rocket_build.mos"] ""
  unless (".fmu" `isSuffixOf` dropWhileEnd isSpace out) $ fail ("FMU generation failed: " ++ out)
  putStrLn out

  -- Regardless of how the FMU was obtained, we must unzip it before CasADi can process it
  -- If there is an existing directory with the same name it is better to explicitly
  -- delete it to prevent potential memory corruption on overwriting.
  cwd <- getCurrentDirectory
  let unzippedPath = cwd ++ "/rocket_fmu_unzipped"
  exists <- doesDirectoryExist unzippedPath
  when exists $ removeDirectoryRecursive unzippedPath
  callProcess "unzip" ["-q", "rocket.fmu", "-d", unzippedPath]

  -- Create a CasADi/DaeBuilder instance from the unzipped FMU
  dae <- DaeBuilder.newWith "rocket" unzippedPath Map.empty
  DaeBuilder.dispWith dae True

  -- Get state vector, initial conditions, bounds
  x <- DaeBuilder.x dae
  lbx <- DaeBuilder.min dae x :: IO [Double]
  ubx <- DaeBuilder.max dae x :: IO [Double]
  x0 <- DaeBuilder.start dae x
  putStrLn ("x:  " ++ show x)
  putStrLn ("lbx:  " ++ show lbx)
  putStrLn ("ubx:  " ++ show ubx)
  putStrLn ("x0:  " ++ show x0)

  -- Get control vector, initial conditions, bounds
  u <- DaeBuilder.u dae
  lbu <- DaeBuilder.min dae u :: IO [Double]
  ubu <- DaeBuilder.max dae u :: IO [Double]
  u0 <- DaeBuilder.start dae u
  putStrLn ("u:  " ++ show u)
  putStrLn ("lbu:  " ++ show lbu)
  putStrLn ("ubu:  " ++ show ubu)
  putStrLn ("u0:  " ++ show u0)

  -- Let's create a CasADi function for evaluating the ODE right-hand-side.
  -- We only need to specify the expressions that are varying:
  f <- DaeBuilder.createIo dae "f" ["x", "u"] ["ode"]

  -- This is a standard CasADi function that can be embedded into CasADi expressions
  print f

  -- We can evaluate it and calculate derivatives as with other CasADi functions
  let [ode0] = C.apply f [DM.new x0, DM.new u0]
  putStrLn ("ode0:  " ++ show ode0)

  -- Analytic first derivatives with sparsities are also available
  let jac = Function.factory f "jac_f" ["x", "u"] ["jac:ode:x", "jac:ode:u"]
      [jacOdeX0, jacOdeU0] = C.apply jac [DM.new x0, DM.new u0] :: [DM]
  putStrLn ("jac_ode_x0:  " ++ show jacOdeX0)
  putStrLn ("jac_ode_u0:  " ++ show jacOdeU0)

  -- Code generation for the functions are currently work in progress
  _ <- Function.generateWith f "fmu_codegen" Map.empty
  pure ()
