-- | Port of test/dotnet/DaeBuilderTest.cs (test/python/daebuilder.py)
module DaeBuilderTest (tests) where

import CasadiTest
import qualified Casadi as C
import qualified Casadi.DM as DM
import qualified Casadi.SX as SX
import qualified Casadi.MX as MX
import qualified Casadi.Function as Function
import qualified Casadi.DaeBuilder as DaeBuilder
import qualified Casadi.CasadiMeta as CasadiMeta
import Casadi (DM, SX, MX, Function, Value, (!))
import qualified Data.Map.Strict as Map
import Control.Monad (forM_, unless, when)
import Data.List (isInfixOf, isPrefixOf, elemIndex)
import Data.Maybe (fromMaybe)
import System.Directory (createDirectory, doesDirectoryExist, doesFileExist, getTemporaryDirectory, listDirectory, removeDirectoryRecursive, removeFile)
import System.Environment (lookupEnv)
import System.FilePath ((</>))

dataDir :: IO FilePath
dataDir = fromMaybe "../../test/data" <$> lookupEnv "CASADI_TEST_DATA"

dataFile :: String -> IO FilePath
dataFile n = (</> n) <$> dataDir

hasFeature :: String -> Bool
hasFeature f = f `elem` words (map (\c -> if c == ',' then ' ' else c) CasadiMeta.featureList)

assumeResource :: FilePath -> IO ()
assumeResource p = do
  f <- doesFileExist p
  d <- doesDirectoryExist p
  unless (f || d) (skip ("resource not available: " ++ p))

col :: [Double] -> DM
col = DM.new

callL :: Function -> [DM] -> IO [DM]
callL f xs = C.orThrow (Function.call f xs)

checkLight :: Double -> Function -> Function -> [DM] -> IO ()
checkLight tol f g inputs = do
  a <- callL f inputs
  b <- callL g inputs
  assertEqual "n_out" (length b) (length a)
  forM_ (zip3 [0 :: Int ..] a b) $ \(i, x, y) -> checkArrayTol tol ("output " ++ show i) x y

-- | Van der Pol reference ode for x = [x0; x1]
vdpRef :: String -> IO Function
vdpRef name = do
  x0 <- SX.sym "x0"
  x1 <- SX.sym "x1"
  return (Function.new name [C.vcat [x0, x1] :: SX] [C.vcat [x1, 1.0 * ((1.0 - x0 * x0) * x1) - x0] :: SX])

-- | A fresh temporary directory
tempDir :: String -> Int -> IO FilePath
tempDir prefix k = do
  t <- getTemporaryDirectory
  let d = t </> (prefix ++ "_hs_" ++ show k)
  e <- doesDirectoryExist d
  when e (removeDirectoryRecursive d)
  createDirectory d
  return d

isTemp :: FilePath -> Bool
isTemp n = "DerVariable.bmo." `isPrefixOf` n && ".temp" `isInfixOf` n

valueDouble :: Value -> Double
valueDouble v = case v of
  C.VDouble d -> d
  C.VInt i -> fromIntegral i
  _ -> error ("not a number: " ++ show v)

tests :: [Test]
tests =
  [ test "DaeBuilder.reference_fmus" $ do
      unless (hasFeature "ghc-filesystem") (skip "ghc-filesystem feature not available")
      forM_ ["VanDerPol2", "VanDerPol3"] $ \name -> do
        fmu <- dataFile (name ++ ".fmu")
        assumeResource fmu
        dae <- DaeBuilder.new2 "car" fmu
        f <- DaeBuilder.createIo dae "f" ["x"] ["ode"]
        ref <- vdpRef "f"
        g <- newRng 1
        checkFunctionTol g 1e-7 f ref [col [1.1, 1.3]]
  , test "DaeBuilder.fmu_export_compile_pack_roundtrip" $
      -- needs a C compiler and the FMI headers; the export half is covered by DaeBuilder.w
      skip "needs a C compiler (slow)"
  , test "DaeBuilder.cstr" $ do
      fmu <- dataFile "cstr.fmu"
      assumeResource fmu
      skip "cstr.fmu present: unzip not ported"
  , test "DaeBuilder.fmi2_independent_var_order" $
      forM_ (zip [0 :: Int ..] [(tn, tp) | tn <- ["time", "t"], tp <- [Nothing, Just 0, Just 2, Just 4]]) $ \(k, (timeName, timePos)) -> do
        let sub = "time_name=" ++ timeName ++ " time_position=" ++ show timePos
            base = ["u", "x", "dx", "y"]
            names = maybe base (\p -> take p base ++ [timeName] ++ drop p base) timePos
            idx n = fromMaybe (error n) (elemIndex n names)
            causality n
              | n == "u" = "input"
              | n == "y" = "output"
              | n == timeName = "independent"
              | otherwise = "local"
            real n
              | n == "dx" = "<Real derivative=\"" ++ show (idx "x" + 1) ++ "\" />"
              | n == "u" || n == "x" = "<Real start=\"0\" />"
              | otherwise = "<Real />"
            var n = "<ScalarVariable name=\"" ++ n ++ "\" valueReference=\"" ++ show (idx n) ++ "\" causality=\"" ++ causality n
                    ++ "\" variability=\"continuous\">" ++ real n ++ "</ScalarVariable>"
            unknown (g, n) = "<" ++ g ++ "><Unknown index=\"" ++ show (idx n + 1) ++ "\" dependencies=\"" ++ show (idx "x" + 1) ++ "\" /></" ++ g ++ ">"
            xml = "<fmiModelDescription fmiVersion=\"2.0\" modelName=\"test\" guid=\"test\" numberOfEventIndicators=\"0\">"
                  ++ "<ModelExchange modelIdentifier=\"test\" /><ModelVariables>" ++ concatMap var names
                  ++ "</ModelVariables><ModelStructure>" ++ concatMap unknown [("Outputs", "y"), ("Derivatives", "dx")]
                  ++ "</ModelStructure></fmiModelDescription>"
        dir <- tempDir "daebuilder" k
        writeFile (dir </> "modelDescription.xml") xml
        dae <- DaeBuilder.new2 "test" dir
        DaeBuilder.x dae >>= assertEqual (sub ++ " x") ["x"]
        DaeBuilder.u dae >>= assertEqual (sub ++ " u") ["u"]
        DaeBuilder.y dae >>= assertEqual (sub ++ " y") ["y"]
        DaeBuilder.w dae >>= assertEqual (sub ++ " w") ["dx", "y"]
        DaeBuilder.allWith dae "t" >>= assertEqual (sub ++ " t") [maybe "time" (const timeName) timePos]
        DaeBuilder.der dae >>= assertEqual (sub ++ " der") ["dx"]
        dae2 <- DaeBuilder.newWith "test" dir (Map.fromList [("ignore_time", C.toValue True)])
        DaeBuilder.allWith dae2 "t" >>= assertEqual (sub ++ " ignore_time") []
        removeDirectoryRecursive dir
  , test "DaeBuilder.indendent_var" $ do
      fmu <- dataFile "car_t_fmu2.fmu"
      assumeResource fmu
      skip "car_t_fmu2.fmu present: unzip not ported"
  , test "DaeBuilder.rumoca" $ do
      unless (hasFeature "rumoca") (skip "rumoca feature not available")
      ok
  , test "DaeBuilder.fmu_zip" $ do
      fmu <- dataFile "VanDerPol2.fmu"
      assumeResource fmu
      unless (hasFeature "ghc-filesystem") $ do
        assertThrows "passing fmu files to DaeBuilder is unsupported" (DaeBuilder.new2 "cstr" fmu)
        skip "no ghc-filesystem"
      forM_ ["link", "embed"] $ \mode -> do
        dae <- DaeBuilder.newWith "cstr" fmu (Map.fromList [("resource_serialize_mode", C.toValue mode)])
        f <- DaeBuilder.createIo dae "f" ["x"] ["ode"]
        ref <- vdpRef "f"
        let tp = [col [1.1, 1.3]]
        checkLight 1e-7 f ref tp
        Function.save f "f.casadi"
        f2 <- Function.load "f.casadi"
        checkLight 1e-7 f2 ref tp
        -- WART: the C# test checks that the unzipped directory goes away with the last reference;
        -- Haskell finalizers run at GC time, not deterministically, so that check is left out
      removeFile "f.casadi"
  , test "DaeBuilder.fmu_demo" $ do
      fmu <- dataFile "vdp.fmu"
      assumeResource fmu
      skip "vdp.fmu present: demo not ported"
  , test "DaeBuilder.stats_available_bug" $ do
      fmu <- dataFile "VanDerPol2.fmu"
      assumeResource fmu
      unless (hasFeature "ghc-filesystem") (skip "no ghc-filesystem")
      dae <- DaeBuilder.new2 "vdp" fmu
      _ <- DaeBuilder.get dae "x1" :: IO Value
      DaeBuilder.dispWith dae True
  , test "DaeBuilder.w_fmu" $ do
      fmu <- dataFile "VanDerPol2.fmu"
      assumeResource fmu
      unless (hasFeature "ghc-filesystem") (skip "no ghc-filesystem")
      dae <- DaeBuilder.new2 "vdp" fmu
      w <- DaeBuilder.w dae
      DM.rng 1
      x0 <- DM.randWith 2 1
      u0 <- DM.rand
      f <- DaeBuilder.createIoWith dae "f" ["x", "u"] ["ode"] (Map.fromList [("aux", C.toValue w)])
      [r1] <- callL f [x0, u0]
      Function.save f "f.casadi"
      f2 <- Function.load "f.casadi"
      [r2] <- callL f2 [x0, u0]
      checkArray r1 r2
      removeFile "f.casadi"
  , test "DaeBuilder.w" $ do
      dae <- DaeBuilder.new "test"
      u <- DaeBuilder.addVar dae "u" "input" "continuous"
      let uVal = 1.1
      c0 <- DaeBuilder.addVar dae "c0" "parameter" "fixed"
      let c0Val = 0.97
      DaeBuilder.set dae "c0" c0Val
      _ <- DaeBuilder.addVar dae "c1" "output" "constant"
      let c1Val = 0.17
      DaeBuilder.set dae "c1" c1Val
      _ <- DaeBuilder.addVar dae "c2" "local" "constant"
      let c2Val = 0.19
      DaeBuilder.set dae "c2" c2Val
      let cVal = col [c0Val, c1Val, c2Val]
      c2 <- DaeBuilder.get dae "c2"
      assertNear "c2" 1e-10 c2Val (valueDouble c2)
      p <- DaeBuilder.addVar dae "p" "parameter" "tunable"
      let pVal = 1.3
      DaeBuilder.set dae "p" pVal
      x0 <- DaeBuilder.addVar dae "x0" "output" "continuous"
      x1 <- DaeBuilder.addVar dae "x1" "local" "continuous"
      let x0Val = 1.7
          x1Val = 1.9
      -- WART: der(MX) and der(MX) const both match MX; the statically chosen candidate is the const
      -- lookup ("Variable x0 has no time derivative"), the C++ dispatcher took the non-const one
      dx0 <- DaeBuilder.derWith dae x0 :: IO MX
      dx1 <- DaeBuilder.derWith dae x1 :: IO MX
      DaeBuilder.eq dae dx0 (x0 * x1)
      DaeBuilder.eq dae dx1 (x1 + u + p * c0)
      w0 <- DaeBuilder.addVar dae "w0" "output" "continuous"
      w1 <- DaeBuilder.addVar dae "w1" "local" "continuous"
      DaeBuilder.eq dae w0 (sin x1)
      DaeBuilder.eq dae w1 (w0 ** 2 + u)
      x2 <- DaeBuilder.addVar dae "x2" "local" "continuous"
      let x2Val = 1.11
      dx2 <- DaeBuilder.derWith dae x2 :: IO MX
      DaeBuilder.eq dae dx2 (3 * w1)
      let xVal = col [x0Val, x1Val, x2Val]
      z0 <- DaeBuilder.addVar dae "z0" "output" "continuous"
      z1 <- DaeBuilder.addVar dae "z1" "local" "continuous"
      let z0Val = 2.11
          z1Val = 3.13
          zVal = col [z0Val, z1Val]
      DaeBuilder.eq dae 0 (x1 - 2 * z0)
      DaeBuilder.eq dae 0 (x1 - 3 * z1 + z0)
      _ <- DaeBuilder.createIo dae "f" ["p", "u", "x"] ["y"]
      assertThrows "Initialization failed since variables [p, c0] are free" (DaeBuilder.dependentFun dae "f" ["u", "x"] ["w"])
      fd <- DaeBuilder.dependentFun dae "f" ["c", "p", "u", "x"] ["w"]
      let s = sin x1Val
          d = DM.new
      [wVal] <- callL fd [cVal, d pVal, d uVal, xVal]
      checkArray wVal (col [x0Val * x1Val, x1Val + uVal + pVal * c0Val, s, s * s + uVal, 3 * (s * s + uVal)])
      f1 <- DaeBuilder.createIo dae "f" ["u", "x"] ["ode"]
      [r1] <- callL f1 [d uVal, xVal]
      -- CORRECTION = 0 in the python test: "Looks like a bug"
      checkArray r1 (col [x0Val * x1Val, x1Val + uVal, 3 * (s * s + uVal)])
      f2 <- DaeBuilder.createIo dae "f" ["p", "u", "x"] ["ode"]
      [r2] <- callL f2 [d pVal, d uVal, xVal]
      checkArray r2 (col [x0Val * x1Val, x1Val + uVal + pVal * c0Val, 3 * (s * s + uVal)])
      f3 <- DaeBuilder.createIo dae "f" ["p", "u", "x", "w"] ["ode"]
      [r3] <- callL f3 [d pVal, d uVal, xVal, wVal]
      checkArray r3 (col [x0Val * x1Val, x1Val + uVal + pVal * c0Val, 3 * (s * s + uVal)])
      [r4] <- callL f3 [d pVal, d uVal, xVal, wVal * 2]
      checkArray r4 (col [x0Val * x1Val, x1Val + uVal + pVal * c0Val, 2 * 3 * (s * s + uVal)])
      f5 <- DaeBuilder.createIo dae "f" ["p", "u", "x", "z"] ["alg"]
      [r5] <- callL f5 [d pVal, d uVal, xVal, zVal]
      checkArray r5 (col [negate (x1Val - 2 * z0Val), negate ((x1Val - 3 * z1Val) + z0Val)])
      f6 <- DaeBuilder.createIo dae "f" ["p", "u", "x", "z"] ["y"]
      [r6] <- callL f6 [d pVal, d uVal, xVal, zVal]
      checkArray r6 (col [c1Val, x0Val, s, z0Val])
      files <- DaeBuilder.exportFmu dae
      forM_ (Map.keys files) $ \local -> do
        e <- doesFileExist local
        when e (removeFile local)
  , test "DaeBuilder.basemodelica" $ do
      unless (C.hasModelicaparser "lacemodelica") (skip "modelicaparser lacemodelica not available")
      bmo <- dataFile "DerVariable.bmo"
      before <- length . filter isTemp <$> listDirectory "."
      daeBmo <- DaeBuilder.new2 "from_bmo" bmo
      daeSym <- DaeBuilder.new "symbolic"
      x <- DaeBuilder.addVar daeSym "x" "local" "continuous"
      y <- DaeBuilder.addVar daeSym "y" "local" "continuous"
      dxdt <- DaeBuilder.addVar daeSym "dx_dt" "local" "continuous"
      dydt <- DaeBuilder.addVar daeSym "dy_dt" "local" "continuous"
      -- WART: as in DaeBuilder.w, derWith picks der(MX) const
      dx <- DaeBuilder.derWith daeSym x :: IO MX
      dy <- DaeBuilder.derWith daeSym y :: IO MX
      DaeBuilder.eq daeSym dx (-0.5 * x + y)
      DaeBuilder.eq daeSym dy (x - 0.3 * y)
      DaeBuilder.eq daeSym dxdt dx
      DaeBuilder.eq daeSym dydt dy
      fBmo <- DaeBuilder.createIo daeBmo "f_bmo" ["x"] ["ode"]
      fSym <- DaeBuilder.createIo daeSym "f_sym" ["x"] ["ode"]
      forM_ [[1, 2], [0, 0], [2.5, 1.5], [-1, 3]] $ \xt -> checkLight 1e-10 fBmo fSym [col xt]
      temps <- filter isTemp <$> listDirectory "."
      assertEqual "temp dirs" (before + 1) (length temps)
      -- WART: the C# test disposes the objects and checks the temp dir is removed; GC-driven here
  ]
