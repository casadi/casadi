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
-- Example how to export FMUs from CasADi
-- Joel Andersson, joel@jaeandersson.com

import qualified Casadi as C
import qualified Casadi.DaeBuilder as DaeBuilder
import qualified Data.Map.Strict as Map
import Casadi (MX, Value (VString))
import Control.Monad (forM_)
import Data.List (isSuffixOf)
import System.Directory (copyFile, createDirectoryIfMissing, getCurrentDirectory, getTemporaryDirectory, removeDirectoryRecursive, removeFile, doesDirectoryExist, doesFileExist)
import System.Environment (lookupEnv)
import System.FilePath (takeDirectory, (</>))
import System.Process (callProcess, readCreateProcessWithExitCode, proc, cwd)

main :: IO ()
main = do
  -- Start with an empty DaeBuilder instance
  dae <- DaeBuilder.new "vdp"

  -- States
  _t <- DaeBuilder.addCausality dae "t" "independent"
  x1 <- DaeBuilder.addCausalityWith dae "x1" "output" (Map.fromList [("start", C.toValue (1 :: Int))])
  x2 <- DaeBuilder.addCausalityWith dae "x2" "output" (Map.fromList [("start", C.toValue (0 :: Int))])
  q <- DaeBuilder.add dae "q"

  -- Input
  u <- DaeBuilder.addCausality dae "u" "input"

  -- Set ODE right-hand-sides
  let der v = DaeBuilder.derWith dae (v :: MX) :: IO MX
  der x1 >>= \d -> DaeBuilder.eq dae d ((1 - x2 * x2) * x1 - x2 + u)
  der x2 >>= \d -> DaeBuilder.eq dae d x1
  der q >>= \d -> DaeBuilder.eq dae d (x1 ** 2 + x2 ** 2 + u ** 2)

  -- Add bounds
  DaeBuilder.setMin dae "u" (-0.75 :: Double)
  DaeBuilder.setMax dae "u" (1 :: Double)
  DaeBuilder.setStart dae "u" (0.5 :: Double)

  -- Print DAE
  DaeBuilder.dispWith dae True

  -- Export FMU
  fmuFiles <- DaeBuilder.exportFmu dae
  putStrLn ("Generated files: " ++ show (Map.keys fmuFiles))

  -- Compile DLL
  fmiHeaders <- maybe "../../external_packages/FMI-Standard-3.0/headers" id <$> lookupEnv "CASADI_FMI_HEADERS"
  name <- DaeBuilder.name dae
  let cfiles = filter (".c" `isSuffixOf`) (Map.keys fmuFiles)
      sofile = name ++ ".so"
  callProcess "gcc" (["--shared", "-fPIC", "-I" ++ fmiHeaders] ++ cfiles ++ ["-o", sofile])
  putStrLn ("Compiled " ++ sofile)
  let files =
              (sofile, "binaries/x86_64-linux/" ++ sofile) : [(f, a) | (f, VString a) <- Map.toList fmuFiles]

  -- Package into an FMU: stage the files under their archive names, then zip
  let fmuname = name ++ ".fmu"
  stage <- (</> (name ++ "_fmu")) <$> getTemporaryDirectory
  doesDirectoryExist stage >>= \e -> if e then removeDirectoryRecursive stage else pure ()
  forM_ files $ \(f, arcname) -> do
    let dest = stage </> arcname
    createDirectoryIfMissing True (takeDirectory dest)
    copyFile f dest
    removeFile f
  fmupath <- (</> fmuname) <$> getCurrentDirectory
  doesFileExist fmupath >>= \e -> if e then removeFile fmupath else pure ()
  _ <- readCreateProcessWithExitCode ((proc "zip" ["-q", "-r", fmupath, "."]) {cwd = Just stage}) ""
  removeDirectoryRecursive stage
  putStrLn ("Created FMU: " ++ fmuname)

  -- Load the FMU in FMPy: Python only
  putStrLn "FMPy not available from Haskell. Skipping FMU simulation."
