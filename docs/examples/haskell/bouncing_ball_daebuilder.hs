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
-- Simulating a bouncing ball with DaeBuilder and event handling
-- Joel Andersson, 2025

import qualified Casadi as C
import qualified Casadi.Internal as I
import qualified Casadi.DaeBuilder as DaeBuilder
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi (DM, MX, (!.), (.<), all_)
import Control.Monad (forM_)
import System.Directory (copyFile, createDirectoryIfMissing, getCurrentDirectory, getTemporaryDirectory, removeDirectoryRecursive, removeFile, doesDirectoryExist, doesFileExist)
import System.FilePath (takeDirectory, (</>))
import System.Process (callProcess, readCreateProcess, proc, cwd)
import System.Environment (lookupEnv)
import Data.List (isSuffixOf)
import Text.Printf (printf)

-- A Function as an option value
-- (no ToValue instance for wrapped classes: built from Casadi.Internal)
functionValue :: Function.Function -> C.Value
functionValue (I.Function fp) = I.VObject (I.Object fp I.t'Function)

main :: IO ()
main = do
  -- Start with an empty DaeBuilder instance
  dae <- DaeBuilder.new "bouncing_ball"

  -- Model variables
  _t <- DaeBuilder.addCausality dae "t" "independent"
  h <- DaeBuilder.addCausalityWith dae "h" "output" (Map.fromList [("start", C.toValue (5 :: Int)), ("initial", C.toValue "exact")])
  v <- DaeBuilder.addCausalityWith dae "v" "output" (Map.fromList [("start", C.toValue (0 :: Int)), ("initial", C.toValue "exact")])

  -- Dynamic equations
  hdot <- DaeBuilder.derWith dae h
  vdot <- DaeBuilder.derWith dae v
  DaeBuilder.eq dae hdot v
  DaeBuilder.eq dae vdot (-9.81)
  DaeBuilder.dispWith dae True

  -- Event dynamics: When h < 0, reinitialize v to -0.8*v
  preV <- DaeBuilder.pre dae v
  r <- DaeBuilder.reinit dae "v" (-0.8 * preV)
  DaeBuilder.when dae (h .< 0) [r]
  DaeBuilder.dispWith dae True

  -- Default experiment
  DaeBuilder.setStartTime dae 0
  DaeBuilder.setStopTime dae 7

  -- Simulate
  t0 <- DaeBuilder.startTime dae
  tf <- DaeBuilder.stopTime dae
  let tgrid = DM.nonzeros (C.linspace (DM.new t0) (DM.new tf) 100)
  f <- DaeBuilder.createDefault dae
  tr <- DaeBuilder.transition dae
  let sim = C.integratorGridWith "sim" "cvodes" f 0 tgrid (Map.fromList [("transition", functionValue tr)])
  x0 <- DaeBuilder.x dae >>= DaeBuilder.start dae
  simres <- C.orThrow (Function.call sim (Map.fromList [("x0", DM.new x0)]))

  -- Visualize the solution: print the height instead
  let hsol = DM.nonzeros ((simres Map.! "xf" :: DM) !. (0, all_))
  forM_ [0, 11 .. length tgrid - 1] $ \k ->
    printf "t = %.4f: h = %.6f\n" (tgrid !! k) (hsol !! k)

  -- Export FMU
  fmuFiles <- DaeBuilder.exportFmu dae
  putStrLn ("Generated files: " ++ show (Map.keys fmuFiles))

  -- Compile DLL
  name <- DaeBuilder.name dae
  let cfiles = filter (".c" `isSuffixOf`) (Map.keys fmuFiles)
      sofile = name ++ ".so"
  here <- getCurrentDirectory
  -- FMI headers of the casadi source tree ($CASADI_SRC, else run from docs/examples/haskell)
  src <- maybe "../../.." id <$> lookupEnv "CASADI_SRC"
  let headers = src </> "external_packages/FMI-Standard-3.0/headers"
  callProcess "gcc" (["--shared", "-fPIC", "-I" ++ headers] ++ cfiles ++ ["-o", sofile])
  putStrLn ("Compiled " ++ sofile)
  let archive = Map.insert sofile ("binaries/x86_64-linux/" ++ sofile)
        (Map.mapMaybe (\val -> case val of C.VString s -> Just s; _ -> Nothing) fmuFiles)

  -- Package into an FMU: stage the files under their archive names, then zip
  let fmuname = name ++ ".fmu"
  tmp <- getTemporaryDirectory
  let stage = tmp </> (name ++ "_fmu")
  exists <- doesDirectoryExist stage
  if exists then removeDirectoryRecursive stage else pure ()
  forM_ (Map.toList archive) $ \(file, arcname) -> do
    let dest = stage </> arcname
    createDirectoryIfMissing True (takeDirectory dest)
    copyFile file dest
    removeFile file
  let fmupath = here </> fmuname
  old <- doesFileExist fmupath
  if old then removeFile fmupath else pure ()
  _ <- readCreateProcess (proc "zip" ["-q", "-r", fmupath, "."]) {cwd = Just stage} ""
  removeDirectoryRecursive stage
  putStrLn ("Created FMU: " ++ fmuname)

  -- Load the FMU in FMPy: Python only
  putStrLn "FMPy not available from Haskell. Skipping FMU simulation."
