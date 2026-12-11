-- | Test harness for the Haskell interface, after test/python/helpers.py and test/dotnet/CasadiTestCase.cs.
-- Base only: a test is a name and an IO action; failures and skips are exceptions.
module CasadiTest
  ( Test (..)
  , test
  , runTests
  , AssertFailed (..)
  , SkipTest (..)
  , assertBool
  , assertEqual
  , assertNear
  , checkArray
  , checkArrayTol
  , checkList
  , assertThrows
  , assertThrowsKind
  , skip
  , requireNlpsol
  , requireConic
  , requireIntegrator
  , requireRootfinder
  , requireLinsol
  , runSlow
  , Rng
  , newRng
  , randDM
  , randDMSparse
  , randomInputs
  , checkFunction
  , checkFunctionTol
  , fullDM
  , ok
  , captureFd
  , captureStdout
  , captureStderr
  , captureBoth
  , assertOutput
  , assertInAnyOutput
  ) where

import qualified Casadi as C
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Casadi.Sparsity as Sparsity
import Casadi (DM)
import Control.Exception
import Control.Monad (forM, forM_, unless, when)
import Data.IORef
import Data.List (isInfixOf)
import Data.Word (Word64)
import Data.Bits (shiftR, xor)
import System.Environment (getArgs, lookupEnv)
import System.Exit (exitWith, ExitCode (..))
import System.IO (IOMode (..), hFlush, hGetContents, hSetEncoding, stdout, stderr, utf8, withFile)
import Foreign.C.Types (CInt (..))
import Foreign.Ptr (Ptr, nullPtr)
import System.Directory (getTemporaryDirectory, removeFile)
import System.Posix.IO (OpenMode (..), closeFd, defaultFileFlags, dup, dupTo, openFd, stdOutput, stdError, creat, trunc)
import System.Posix.Types (Fd)

data Test = Test String (IO ())

-- | A named test
test :: String -> IO () -> Test
test = Test

newtype AssertFailed = AssertFailed String

instance Show AssertFailed where
  show (AssertFailed m) = m

instance Exception AssertFailed

-- | The test does not apply here (missing plugin, slow test, ...)
newtype SkipTest = SkipTest String

instance Show SkipTest where
  show (SkipTest m) = m

instance Exception SkipTest

ok :: IO ()
ok = return ()

assertBool :: String -> Bool -> IO ()
assertBool msg c = unless c (throwIO (AssertFailed msg))

assertEqual :: (Eq a, Show a) => String -> a -> a -> IO ()
assertEqual what expected actual =
  unless (expected == actual) $ throwIO (AssertFailed (what ++ ": expected " ++ show expected ++ ", got " ++ show actual))

-- | Within tol, relative to max(1, |expected|)
assertNear :: String -> Double -> Double -> Double -> IO ()
assertNear what tol expected actual =
  unless (near tol expected actual) $ throwIO (AssertFailed (what ++ ": expected " ++ show expected ++ ", got " ++ show actual))

near :: Double -> Double -> Double -> Bool
near tol e a = (isNaN e && isNaN a) || e == a || abs (a - e) <= tol * max 1 (abs e)

-- | The dense entries, one list per row
fullDM :: DM -> [[Double]]
fullDM = DM.full

-- | Same shape, entries equal to within 1e-10
checkArray :: DM -> DM -> IO ()
checkArray = checkArrayTol 1e-10 ""

checkArrayTol :: Double -> String -> DM -> DM -> IO ()
checkArrayTol tol msg a b = do
  a' <- evaluate a
  b' <- evaluate b
  let where_ = if null msg then "" else msg ++ ": "
  assertEqual (where_ ++ "size1") (DM.size1 b') (DM.size1 a')
  assertEqual (where_ ++ "size2") (DM.size2 b') (DM.size2 a')
  forM_ (zip [0 :: Int ..] (zip (fullDM a') (fullDM b'))) $ \(i, (ra, rb)) ->
    forM_ (zip [0 :: Int ..] (zip ra rb)) $ \(j, (u, w)) ->
      unless (near tol w u) $
        throwIO (AssertFailed (where_ ++ "entry (" ++ show i ++ "," ++ show j ++ "): " ++ show u ++ " vs " ++ show w ++ "\n" ++ show a' ++ "\n" ++ show b'))

-- | Entries of a vector against a list
checkList :: String -> Double -> [Double] -> DM -> IO ()
checkList what tol expected a = do
  let got = concat (fullDM a)
  assertEqual (what ++ ": length") (length expected) (length got)
  forM_ (zip3 [0 :: Int ..] expected got) $ \(i, e, g) -> assertNear (what ++ "[" ++ show i ++ "]") tol e g

-- | The action throws a SwigError whose message contains s
assertThrows :: String -> IO a -> IO ()
assertThrows s act = do
  r <- try (act >>= evaluate)
  case r of
    Left e | s `isInfixOf` C.swigErrorMessage e -> return ()
           | otherwise -> throwIO (AssertFailed ("expected '" ++ s ++ "' in: " ++ C.swigErrorMessage e))
    Right _ -> throwIO (AssertFailed ("expected an exception containing '" ++ s ++ "'"))

-- | The action throws a SwigError of the given kind
assertThrowsKind :: C.SwigErrorKind -> IO a -> IO ()
assertThrowsKind k act = do
  r <- try (act >>= evaluate)
  case r of
    Left e -> assertEqual "error kind" k (C.swigErrorKind e)
    Right _ -> throwIO (AssertFailed ("expected a " ++ show k))

skip :: String -> IO a
skip why = throwIO (SkipTest why)

requireNlpsol, requireConic, requireIntegrator, requireRootfinder, requireLinsol :: String -> IO ()
requireNlpsol n = unless (C.hasNlpsol n) (skip ("no nlpsol " ++ n))
requireConic n = unless (C.hasConic n) (skip ("no conic " ++ n))
requireIntegrator n = unless (C.hasIntegrator n) (skip ("no integrator " ++ n))
requireRootfinder n = unless (C.hasRootfinder n) (skip ("no rootfinder " ++ n))
requireLinsol n = unless (C.hasLinsol n) (skip ("no linsol " ++ n))

-- | Slow tests run with CASADI_HASKELL_RUN_SLOW set
runSlow :: IO Bool
runSlow = (/= Nothing) <$> lookupEnv "CASADI_HASKELL_RUN_SLOW"

-- | A seeded generator (SplitMix64)
newtype Rng = Rng (IORef Word64)

newRng :: Word64 -> IO Rng
newRng s = Rng <$> newIORef s

nextWord :: Rng -> IO Word64
nextWord (Rng r) = do
  s <- readIORef r
  let s' = s + 0x9E3779B97F4A7C15
      z1 = (s' `xor` (s' `shiftR` 30)) * 0xBF58476D1CE4E5B9
      z2 = (z1 `xor` (z1 `shiftR` 27)) * 0x94D049BB133111EB
  writeIORef r s'
  return (z2 `xor` (z2 `shiftR` 31))

uniform :: Rng -> IO Double
uniform g = (\w -> fromIntegral (w `shiftR` 11) / 9007199254740992) <$> nextWord g

gaussian :: Rng -> IO Double
gaussian g = do
  u1 <- (1 -) <$> uniform g
  u2 <- uniform g
  return (sqrt (-2 * log u1) * cos (2 * pi * u2))

-- | Random dense matrix, normally distributed entries
randDM :: Rng -> Int -> Int -> IO DM
randDM g n m
  | n == 0 || m == 0 = return (DM.newWith n m :: DM)
  | otherwise = DM.new <$> forM [1 .. n] (\_ -> forM [1 .. m] (\_ -> gaussian g))

-- | Random matrix with about a fraction density of nonzeros
randDMSparse :: Rng -> Int -> Int -> Double -> IO DM
randDMSparse g n m density = do
  entries <- fmap concat $ forM [0 .. m - 1] $ \j -> fmap concat $ forM [0 .. n - 1] $ \i -> do
    u <- uniform g
    v <- gaussian g
    return [(i, j, v) | u < density]
  let sp = Sparsity.triplet n m [i | (i, _, _) <- entries] [j | (_, j, _) <- entries]
  return (DM.newWith sp (DM.new [v | (_, _, v) <- entries]))

-- | Random inputs matching the sparsity of f's inputs
randomInputs :: Rng -> Function.Function -> IO [DM]
randomInputs g f = forM [0 .. Function.nIn f - 1] $ \i -> randFor g (Function.sparsityIn f i)

randFor :: Rng -> Sparsity.Sparsity -> IO DM
randFor g sp = do
  v <- forM [1 .. Sparsity.nnz sp] (\_ -> gaussian g)
  return (DM.newWith sp (if null v then DM.newWith (0 :: Int) (1 :: Int) else DM.new v))

callDM :: Function.Function -> [DM] -> IO [DM]
callDM f xs = C.orThrow (Function.call f xs)

-- | f and g agree on inputs, also their Jacobians and first-order sweeps (checkfunction in helpers.py)
checkFunction :: Rng -> Function.Function -> Function.Function -> [DM] -> IO ()
checkFunction g = checkFunctionTol g 1e-9

checkFunctionTol :: Rng -> Double -> Function.Function -> Function.Function -> [DM] -> IO ()
checkFunctionTol g tol f h inputs = do
  assertEqual "nIn" (Function.nIn h) (Function.nIn f)
  assertEqual "nOut" (Function.nOut h) (Function.nOut f)
  a <- callDM f inputs
  b <- callDM h inputs
  forM_ (zip3 [0 :: Int ..] a b) $ \(i, x, y) -> checkArrayTol tol ("output " ++ show i) x y
  ja <- callDM (Function.jacobian f) (inputs ++ a)
  jb <- callDM (Function.jacobian h) (inputs ++ b)
  forM_ (zip3 [0 :: Int ..] ja jb) $ \(i, x, y) -> checkArrayTol tol ("jacobian block " ++ show i) x y
  fseeds <- forM [0 .. Function.nIn f - 1] $ \i -> randFor g (Function.sparsityIn f i)
  aseeds <- forM [0 .. Function.nOut f - 1] $ \i -> randFor g (Function.sparsityOut f i)
  fa <- callDM (Function.forward f 1) (inputs ++ a ++ fseeds)
  fb <- callDM (Function.forward h 1) (inputs ++ a ++ fseeds)
  forM_ (zip3 [0 :: Int ..] fa fb) $ \(i, x, y) -> checkArrayTol tol ("forward " ++ show i) x y
  ra <- callDM (Function.reverse f 1) (inputs ++ a ++ aseeds)
  rb <- callDM (Function.reverse h 1) (inputs ++ a ++ aseeds)
  forM_ (zip3 [0 :: Int ..] ra rb) $ \(i, x, y) -> checkArrayTol tol ("reverse " ++ show i) x y

-- | Runs the tests whose name contains one of the arguments (all without arguments)
runTests :: [Test] -> IO ()
runTests tests = do
  args <- getArgs
  let selected = [t | t@(Test n _) <- tests, null args || any (`isInfixOf` n) args]
  trace <- (/= Nothing) <$> lookupEnv "CASADI_HASKELL_TEST_TRACE"
  results <- forM selected $ \(Test n act) -> do
    when trace $ putStrLn ("run  " ++ n) >> hFlush stdout
    r <- try (act >> hFlush stdout)
    case r of
      Right () -> putStrLn ("ok   " ++ n) >> return (1, 0, 0)
      Left e
        | Just (SkipTest why) <- fromException e -> putStrLn ("skip " ++ n ++ ": " ++ why) >> return (0, 1, 0)
        | otherwise -> putStrLn ("FAIL " ++ n ++ ": " ++ firstLines (displayException (e :: SomeException))) >> return (0, 0, 1)
  let (p, s, f) = foldr (\(a, b, c) (x, y, z) -> (a + x, b + y, c + z)) (0 :: Int, 0 :: Int, 0 :: Int) results
  putStrLn (show p ++ " passed, " ++ show s ++ " skipped, " ++ show f ++ " failed of " ++ show (length selected))
  when (f > 0) $ exitWith (ExitFailure 1)
  where
    firstLines = unlines' . take 6 . lines
    unlines' = foldr1 (\a b -> a ++ "\n     " ++ b)

foreign import ccall unsafe "fflush" c_fflush :: Ptr () -> IO CInt

-- | What the action prints to a file descriptor (stdout or stderr), where casadi's C++ prints too;
-- the descriptor is restored also when the action throws
captureFd :: Fd -> IO a -> IO (Either SomeException a, String)
captureFd target act = do
  flushAll
  tmp <- getTemporaryDirectory
  let path = tmp ++ "/casadi_hs_capture_" ++ show target ++ ".txt"
  saved <- dup target
  fd <- openFd path WriteOnly defaultFileFlags {creat = Just 0o600, trunc = True}
  _ <- dupTo fd target
  closeFd fd
  r <- try (act >>= evaluate) `finally` (flushAll >> dupTo saved target >> closeFd saved)
  -- casadi prints UTF-8 whatever the locale
  s <- withFile path ReadMode (\h -> hSetEncoding h utf8 >> hGetContents h >>= \c -> length c `seq` return c)
  removeFile path
  return (r, s)
  where
    flushAll = hFlush stdout >> hFlush stderr >> c_fflush nullPtr >> return ()

-- | What the action prints to stdout; its exceptions propagate
captureStdout :: IO a -> IO String
captureStdout act = do
  (r, s) <- captureFd stdOutput act
  either throwIO (const (return s)) r

captureStderr :: IO a -> IO String
captureStderr act = do
  (r, s) <- captureFd stdError act
  either throwIO (const (return s)) r

-- | The exception message (if any), stdout and stderr of the action
captureBoth :: IO a -> IO (String, String, String)
captureBoth act = do
  (inner, out) <- captureFd stdOutput (captureFd stdError act)
  let (r, err) = either (\e -> (Left e, "")) id inner
  return (either message (const "") r, out, err)
  where
    message e = maybe (displayException e) C.swigErrorMessage (fromException e)

-- | The action prints s to stdout
assertOutput :: String -> IO a -> IO ()
assertOutput s act = do
  o <- captureStdout act
  assertBool ("expected '" ++ s ++ "' in output:\n" ++ o) (s `isInfixOf` o)

-- | helpers.py assertInAnyOutput: s in the exception message, stdout or stderr
assertInAnyOutput :: String -> IO a -> IO ()
assertInAnyOutput s act = do
  (e, o, er) <- captureBoth act
  assertBool ("error: <<<" ++ e ++ ">>> stdout: <<<" ++ o ++ ">>> stderr: <<<" ++ er ++ ">>>")
    (any (s `isInfixOf`) [e, o, er])
