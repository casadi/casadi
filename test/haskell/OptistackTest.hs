-- | Port of test/dotnet/OptistackTest.cs (test/python/optistack.py)
module OptistackTest (tests) where

import CasadiTest
import qualified Casadi as C
import qualified Casadi.DM as DM
import qualified Casadi.SX as SX
import qualified Casadi.MX as MX
import qualified Casadi.Function as Function
import qualified Casadi.Opti as Opti
import qualified Casadi.OptiSol as OptiSol
import qualified Casadi.OptiAdvanced as OptiAdvanced
import qualified Casadi.Sparsity as Sparsity
import qualified Casadi.OptiCallback.Impl as OCI
import Casadi (DM, MX, Value, (!), (!.), (.<=), (.>=), (.<), (.>), (.==), all_, list)
import Control.Exception (try, SomeException, evaluate)
import Control.Monad (forM, forM_, unless, when)
import Data.IORef
import Data.List (isInfixOf)
import qualified Data.Map.Strict as Map
import Data.Maybe (isNothing)
import Foreign.StablePtr (newStablePtr, freeStablePtr)

nlpsolver :: String
nlpsolver = "ipopt"

tol :: Int -> Double
tol digits = 10 ^^ negate digits

inf :: MX
inf = 1 / 0

dict :: [(String, Value)] -> Map.Map String Value
dict = Map.fromList

v :: C.ToValue a => a -> Value
v = C.toValue

callDM :: Function.Function -> [DM] -> IO [DM]
callDM f xs = C.orThrow (Function.call f xs)

-- | A new problem, with ipopt required
newOpti :: IO Opti.Opti
newOpti = requireNlpsol "ipopt" >> Opti.new

ipopt :: Opti.Opti -> IO ()
ipopt opti = Opti.solver opti nlpsolver

dumpOptions :: [String] -> Map.Map String Value
dumpOptions fs =
  dict
    [ ("specific_options", v (dict [(f, v (dict [("final_options", v (fo f))])) | f <- fs]))
    , ("ipopt.nlp_scaling_method", v "none")
    , ("ipopt.mumps_permuting_scaling", v (0 :: Int))
    , ("ipopt.mumps_scaling", v (0 :: Int))
    ]
  where
    fo f = if f == "nlp_f" then dict [("dump_in", v True), ("dump_out", v True)] else dict [("dump_out", v True)]

checkFunctionLight :: Function.Function -> Function.Function -> [DM] -> IO ()
checkFunctionLight trial solution inputs = forM_ [1 :: Int, 2] $ \_ -> do
  a <- callDM trial inputs
  b <- callDM solution inputs
  assertEqual "nOut" (Function.nOut solution) (Function.nOut trial)
  assertEqual "nIn" (Function.nIn solution) (Function.nIn trial)
  forM_ [0 .. Function.nOut trial - 1] $ \i ->
    unless (Sparsity.isEmpty (Function.sparsityOut trial i) || Sparsity.isEmpty (Function.sparsityOut solution i)) $
      checkArrayTol 1e-9 ("output " ++ show i) (a !! i) (b !! i)

iterCount :: OptiSol.OptiSol -> IO Int
iterCount sol = do
  st <- OptiSol.stats sol
  case Map.lookup "iter_count" st of
    Just (C.VInt i) -> return i
    other -> fail ("iter_count: " ++ show other)

-- | The action does not throw
assertNoThrow :: IO a -> IO ()
assertNoThrow act = act >>= \_ -> ok

-- | A check that must fail
assertFails :: IO () -> IO ()
assertFails act = do
  r <- try act
  case r of
    Left (AssertFailed _) -> ok
    Right () -> assertBool "expected the check to fail" False

-- | Any SwigError
assertSwigError :: IO a -> IO ()
assertSwigError act = do
  r <- try (act >>= evaluate)
  case r of
    Left (_ :: C.SwigError) -> ok
    Right _ -> assertBool "expected a SwigError" False

dbg :: Opti.Opti -> IO OptiAdvanced.OptiAdvanced
dbg = Opti.debug

-- | opti.debug.value(e). WART: Opti.debug returns a copy of the problem as it is at that moment (C# re-reads the
-- property on every access); a debug object bound once in IO misses later changes, so it is taken per query
dvalue :: Opti.Opti -> MX -> IO DM
dvalue opti e = dbg opti >>= \d -> OptiAdvanced.value d e

dvalueWith :: Opti.Opti -> MX -> [MX] -> IO DM
dvalueWith opti e cs = dbg opti >>= \d -> OptiAdvanced.valueWith d e cs

solOpti :: OptiSol.OptiSol -> IO Opti.Opti
solOpti = OptiSol.opti

testConicQrqp :: IO ()
testConicQrqp = do
  requireConic "qrqp"
  opti <- Opti.newWith "conic"
  x <- Opti.variableWith opti 2 1 "full"
  Opti.minimize opti (C.dot x x)
  Opti.subjectTo opti (x ! 0 .>= 2)
  Opti.subjectTo opti (x ! 1 .>= 3)
  Opti.solver opti "qrqp"
  sol <- Opti.solve opti
  OptiSol.value sol x >>= \r -> checkArray r (DM.new [2, 3 :: Double])
  assertThrows "conic" (Opti.newWith "foo")

testLookup :: IO ()
testLookup = do
  opti <- newOpti
  x <- Opti.variableWith opti 2 1 "full"
  y <- Opti.variableWith opti 2 1 "full"
  Opti.subjectTo opti (x .>= y)
  d <- dbg opti
  [s0, s1, s2, s3] <- forM [0 .. 3] $ \i -> show <$> OptiAdvanced.xLookup d i
  assertEqual "lookup 0 1" s0 s1
  assertEqual "lookup 2 3" s2 s3
  assertBool "lookup 1 2 differ" (s1 /= s2)

-- | x, y, z with (x - y^2)^2 subject to x + y >= 1, z + x >= 1
nProblem :: Bool -> IO OptiSol.OptiSol
nProblem asList = do
  opti <- newOpti
  x <- Opti.variable opti
  y <- Opti.variable opti
  z <- Opti.variable opti
  Opti.minimize opti ((x - y ** 2) ** 2)
  if asList
    then Opti.subjectToList opti [x + y .>= 1, z + x .>= 1]
    else Opti.subjectTo opti (x + y .>= 1) >> Opti.subjectTo opti (z + x .>= 1)
  ipopt opti
  Opti.solve opti

checkN :: OptiSol.OptiSol -> IO ()
checkN sol = do
  o <- solOpti sol
  Opti.nx o >>= assertEqual "nx" 3
  Opti.ng o >>= assertEqual "ng" 2
  Opti.np o >>= assertEqual "np" 0

testToFunction :: IO ()
testToFunction = do
  opti <- newOpti
  x <- Opti.variable opti
  y <- Opti.variable opti
  p <- Opti.parameter opti
  Opti.minimize opti (y ** 2 + sin (x - y - p) ** 2)
  Opti.subjectTo opti (x + y .>= 1)
  ipopt opti
  lamg <- Opti.lamG opti
  f <- Opti.toFunction opti "F" [x, p, lamg] [x, y]
  _ <- callDM f [0, 0.1, 0]
  forM_ [[0.1, 0.1, 0], [0, 2, 0], [100, 1, 0]] $ \a -> callDM f a >>= print

  opti2 <- Opti.new
  x2 <- Opti.variable opti2
  y2 <- Opti.variable opti2
  z2 <- Opti.variable opti2
  p2 <- Opti.parameter opti2
  Opti.minimize opti2 (sin ((x2 + y2 - p2) * (2 * pi)) ** 2 + sin (z2 * pi) ** 2)
  Opti.subjectTo opti2 (x2 .== y2 * 2)
  ipopt opti2
  g <- Opti.toFunction opti2 "F" [C.vcat [x2, y2, z2], p2] [C.vcat [x2, y2, z2]]
  let at fn a = head <$> callDM fn [DM.new (a :: [Double]), 6]
  at g [3.9, 1.8, 0] >>= \r -> checkArray r (DM.new [4, 2, 0 :: Double])
  at g [0, 1, 0] >>= \r -> checkArray r (DM.new [2 / 3, 1 / 3, 0 :: Double])
  at g [3.9, 1.8, 7.8] >>= \r -> checkArray r (DM.new [4, 2, 8 :: Double])
  at g [0, 1, 7.8] >>= \r -> checkArray r (DM.new [2 / 3, 1 / 3, 8 :: Double])
  g2 <- Opti.toFunction opti2 "F" [C.vcat [z2, x2, y2], p2] [C.vcat [x2, y2, z2]]
  at g2 [7.8, 3.9, 1.8] >>= \r -> checkArray r (DM.new [4, 2, 8 :: Double])
  at g2 [7.8, 0, 1] >>= \r -> checkArray r (DM.new [2 / 3, 1 / 3, 8 :: Double])

  b <- Opti.variable opti2
  opti3 <- Opti.new
  x3 <- Opti.variable opti3
  y3 <- Opti.variable opti3
  z3 <- Opti.variable opti3
  a3 <- Opti.variable opti3
  p3 <- Opti.parameter opti3
  Opti.minimize opti3 (sin ((x3 + y3 - p3) * (2 * pi)) ** 2 + sin (z3 * pi) ** 2)
  Opti.subjectTo opti3 (x3 .== y3 * 2)
  ipopt opti3
  let outs = [C.vcat [x3, y3, z3]]
  assertThrows "Argument 0" (Opti.toFunction opti3 "F" [C.vcat [x3, 2]] outs)
  assertThrows "Argument 1" (Opti.toFunction opti3 "F" [y3, C.vcat [x3, 2]] outs)
  assertThrows "not independent" (Opti.toFunction opti3 "F" [x3, x3] outs)
  _ <- Opti.toFunction opti3 "F" [a3] outs
  assertThrows "belonging to a different instance" (Opti.toFunction opti3 "F" [b] outs)

-- x3 at index 0: a variable of the parameterized problem
sparseProblem :: IO (Opti.Opti, MX, MX)
sparseProblem = do
  opti <- newOpti
  x <- Opti.variableWith opti 3 1 "full"
  p <- Opti.parameter opti
  Opti.minimize opti ((p * x ! 1 - (x ! 0) ** 2) ** 2)
  Opti.subjectTo opti (x ! 0 + x ! 1 * 3 .== 1)
  ipopt opti
  Opti.setValue opti p 3
  return (opti, x, p)

testStructure :: IO ()
testStructure = do
  (opti, _, _) <- sparseProblem
  sol <- Opti.solve opti
  solver <- solOpti sol >>= dbg >>= OptiAdvanced.casadiSolver
  ox <- Opti.x opti
  op <- Opti.p opti
  og <- Opti.g opti
  of_ <- Opti.f opti
  lamg <- Opti.lamG opti
  -- WART: the local helpers need signatures, else LitDefault types their MX argument as Double
  let val :: MX -> IO DM
      val e = OptiSol.value sol e
      jacG = Function.getFunctionWith solver "nlp_jac_g"
      gradF = Function.getFunctionWith solver "nlp_grad_f"
      hessL = Function.getFunctionWith solver "nlp_hess_l"
  a <- val (C.jacobian og ox :: MX)
  b <- val (C.apply jacG [ox, op] !! 1)
  checkArray a b
  a2 <- val (C.gradient of_ ox :: MX)
  b2 <- val (C.apply gradF [ox, op] !! 1)
  checkArray a2 b2
  hessLag <- val (fst (C.hessian (of_ + C.dot lamg og) ox) :: MX)
  let h = C.apply1 hessL [ox, op, 1, lamg]
  h2 <- val (C.tril2symm (MX.t h) :: MX)
  checkArray hessLag h2

testWarmstart :: IO ()
testWarmstart = do
  opti <- newOpti
  x <- Opti.variableWith opti 2 1 "full"
  p <- Opti.parameter opti
  Opti.minimize opti ((p * x ! 1 - (x ! 0) ** 2) ** 2)
  Opti.subjectTo opti (x ! 0 + x ! 1 * 3 .== 1)
  ipopt opti
  Opti.setValue opti p 3
  sol1 <- Opti.solve opti
  Opti.setValue opti p 4
  solb <- Opti.solve opti
  xb <- OptiSol.value solb x
  x1 <- OptiSol.value sol1 x
  assertFails (checkArray xb x1)
  it <- iterCount solb
  assertBool "iterations" (it /= 0)
  sol <- Opti.solve opti
  iterCount sol >>= \i -> assertBool "same iterations" (i == it)
  OptiSol.valueVariables sol >>= Opti.setInitialList opti
  sol2 <- Opti.solve opti
  iterCount sol2 >>= \i -> assertBool "warm start iterations" (i /= it)
  OptiSol.valueParameters sol1 >>= Opti.setValueList opti
  sol3 <- Opti.solve opti
  x3 <- OptiSol.value sol3 x
  checkArrayTol (tol 6) "" x3 x1

testSetValueExpr :: IO ()
testSetValueExpr = do
  opti <- newOpti
  p <- Opti.parameterWith opti 3 1 "full"
  vv <- Opti.parameterWith opti 2 1 "full"
  x <- Opti.variableWith opti 2 1 "full"
  let valueOf :: MX -> [Double] -> IO ()
      valueOf e expected = dvalue opti e >>= \r -> checkArray r (DM.new expected)
  Opti.setValue opti p 0
  Opti.setValue opti vv 0
  Opti.setValue opti (p ! 0) 3
  valueOf p [3, 0, 0]
  Opti.setValue opti (p ! list [0, 2]) 2
  valueOf p [2, 0, 2]
  Opti.setValue opti (p ! list [0, 2]) (DM.new [1, 2 :: Double])
  valueOf p [1, 0, 2]
  Opti.setValue opti (p ! list [2, 0]) (DM.new [1, 2 :: Double])
  valueOf p [2, 0, 1]
  Opti.setValue opti (C.vvcat [vv, p]) (DM.new [1, 2, 3, 4, 5 :: Double])
  valueOf p [3, 4, 5]
  valueOf vv [1, 2]
  Opti.setValue opti p 0
  Opti.setValue opti (C.vvcat [p ! 0, p ! 0]) (DM.new [4, 4 :: Double])
  valueOf p [4, 0, 0]
  assertThrows "ambiguous" (Opti.setValue opti (C.vvcat [p ! 0, p ! 0]) (DM.new [4, 5 :: Double]))
  assertThrows "cannot set a value for a variable" (Opti.setValue opti (C.vvcat [p, x, vv]) (DM.new [4, 5 :: Double]))
  Opti.setValue opti p 0
  Opti.setValue opti (p ! 0 * 3) 3
  valueOf p [1, 0, 0]
  assertThrows "cannot set initial/value of an arbitrary expression" (Opti.setValue opti (p ! 0 + p ! 1) 3)
  Opti.setValue opti (C.vvcat [vv, 3]) (DM.new [1, 2, 3 :: Double])
  Opti.setValue opti (C.vvcat [2, vv, 5, p]) (DM.new [2, 3, 4, 5, 6, 7, 8 :: Double])
  Opti.setValue opti (C.vvcat [2, vv, 5, p, vv]) (DM.new [2, 3, 4, 5, 6, 7, 8, 3, 4 :: Double])
  assertThrows "inconsistent" (Opti.setValue opti (C.vvcat [vv, 3]) (DM.new [1, 2, 4 :: Double]))
  assertThrows "inconsistent" (Opti.setValue opti (C.vvcat [2, vv, 5, p]) (DM.new [5, 3, 4, 2, 6, 7, 8 :: Double]))
  assertThrows "ambiguous" (Opti.setValue opti (C.vvcat [2, vv, 5, p, vv]) (DM.new [2, 3, 4, 5, 6, 7, 8, 4, 3 :: Double]))

testShapes :: IO ()
testShapes = do
  opti <- newOpti
  f <- Opti.variableWith opti 10 1 "full"
  x <- Opti.variableWith opti 2 11 "full"
  Opti.subjectTo opti (x !. (all_, 0) .== x !. (all_, 1))
  Opti.subjectTo opti (-1 .<= (f .<= 1))
  ipopt opti
  Opti.minimize opti (C.sum1 f)
  assertNoThrow (Opti.solve opti)

testSymbBoundedShapes :: IO ()
testSymbBoundedShapes = do
  opti <- newOpti
  y <- Opti.variable opti
  x <- Opti.variable opti
  Opti.subjectTo opti (0 .<= (y .<= x))
  ipopt opti
  Opti.minimize opti (x ** 2 + (y - 6) ** 2)
  Opti.subjectTo opti (x .<= 3)
  sol <- Opti.solve opti
  OptiSol.value sol y >>= \r -> checkArrayTol (tol 3) "" r 3

testSymbParametric :: IO ()
testSymbParametric = do
  opti <- newOpti
  y <- Opti.parameterWith opti 3 1 "full"
  x <- Opti.parameterWith opti 3 1 "full"
  assertThrows "!parametric[0]" (Opti.subjectTo opti (x .<= y))

testCallback :: IO ()
testCallback = do
  opti <- newOpti
  x <- Opti.variable opti
  y <- Opti.variable opti
  p <- Opti.parameter opti
  Opti.minimize opti ((x - 1) ** 4 + (y - p) ** 4)
  ipopt opti
  ret <- newIORef (Map.empty :: Map.Map String DM)
  let record k = OCI.fromImpl OCI.defImpl
        { OCI.call = Just $ \_ -> do
            val <- dvalue opti p
            modifyIORef ret (Map.insertWith (\_ old -> old) k val)
        }
      got k = Map.lookup k <$> readIORef ret
      gotIs k n = got k >>= \r -> case r of
        Just val -> assertEqual k n (DM.toDouble val)
        Nothing -> assertBool ("no " ++ k) False
  -- WART: C++ holds the callbacks without owning them: stable pointers keep the Haskell objects alive
  cbA <- record "a"
  keepA <- newStablePtr cbA
  Opti.callbackClassWith opti cbA
  forM_ [3, 2, 3] $ \n -> do
    Opti.setValue opti p (DM.new (n :: Double))
    writeIORef ret Map.empty
    _ <- Opti.solve opti
    gotIs "a" n
  Opti.callbackClass opti
  writeIORef ret Map.empty
  _ <- Opti.solve opti
  got "a" >>= assertBool "callback cleared" . isNothing
  cbB <- record "b"
  keepB <- newStablePtr cbB
  Opti.callbackClassWith opti cbB
  _ <- Opti.solve opti
  gotIs "b" 3
  opti2 <- Opti.copy opti
  writeIORef ret Map.empty
  _ <- Opti.solve opti2
  readIORef ret >>= assertBool "copy has no callback" . Map.null
  freeStablePtr keepA
  freeStablePtr keepB

testDebugValue :: IO ()
testDebugValue = do
  opti <- newOpti
  p <- Opti.parameter opti
  Opti.setValue opti p 3
  dvalue opti (p ** 2) >>= \r -> checkArray r 9
  x <- Opti.variable opti
  let notSolved = "This action is forbidden since you have not solved the Opti stack yet"
  assertThrows notSolved (dvalue opti (x ** 2))
  assertThrows "You cannot set a value for a variable" (Opti.setValue opti x 2)
  assertThrows "You cannot set a value for a variable" (Opti.setValueList opti [x .== 2])
  Opti.setInitial opti x 2
  assertThrows "You cannot set an initial value for a parameter" (Opti.setInitial opti p 2)
  assertThrows "You cannot set an initial value for a parameter" (Opti.setInitialList opti [p .== 2])
  assertThrows notSolved (dvalue opti (x ** 2))
  ini <- Opti.initial opti
  dvalueWith opti (x ** 2) ini >>= \r -> checkArray r 4
  y <- Opti.variable opti
  assertThrows notSolved (dvalue opti (x * y))

testPrint :: IO ()
testPrint = do
  opti <- newOpti
  s0 <- Opti.str opti
  putStrLn s0
  assertBool "variables" ("variables" `isInfixOf` s0)
  d <- dbg opti
  OptiAdvanced.str d >>= assertBool "debug variables" . ("variables" `isInfixOf`)
  x <- Opti.variable opti
  y <- Opti.variable opti
  _ <- Opti.parameter opti
  Opti.str opti >>= putStrLn
  Opti.minimize opti ((x ** 2 - y) ** 2)
  ipopt opti
  sol <- Opti.solve opti
  OptiSol.str sol >>= putStrLn
  opti2 <- Opti.new
  x2 <- Opti.variable opti2
  y2 <- Opti.variable opti2
  _ <- Opti.parameter opti2
  Opti.subjectTo opti2 ((x2 ** 2 - y2) ** 2 .<= 1)
  ipopt opti2
  sol2 <- Opti.solve opti2
  OptiSol.str sol2 >>= assertBool "sol variables" . ("variables" `isInfixOf`)

testFlow :: IO ()
testFlow = do
  opti <- newOpti
  x <- Opti.variable opti
  y <- Opti.variable opti
  p <- Opti.parameter opti
  w <- MX.sym "w"
  Opti.minimize opti (x ** 2)
  ipopt opti
  sol <- Opti.solve opti
  assertThrows "do not appear in the constraints and objective" (OptiSol.value sol y)
  assertThrows "decision variable" (OptiSol.value sol y)
  -- WART: the C# test also finds its source file name (the caller's frame) in these messages; the Haskell
  -- interface records no Haskell call stack in Opti's user_dict, so those assertions are left out
  let outside = "MX symbol 'w' of shape 1x1, declared outside of Opti."
  assertThrows outside (OptiSol.value sol w)
  assertThrows outside (Opti.subjectTo opti (w .<= 2))
  assertThrows outside (Opti.minimize opti w)
  Opti.minimize opti ((x - p) ** 2)
  assertThrows "You have forgotten to assign a value to a parameter" (Opti.solve opti)
  assertThrows "Opti parameter" (Opti.solve opti)
  Opti.setValue opti p 5
  _ <- Opti.solve opti
  _ <- dvalue opti x
  Opti.setValue opti p 9
  _ <- dvalue opti p
  let notSolved = "This action is forbidden since you have not solved the Opti stack yet"
  assertThrows notSolved (dvalue opti x)
  _ <- Opti.solve opti
  Opti.setInitial opti x 3
  _ <- dvalue opti p
  assertThrows notSolved (dvalue opti x)
  let con0 = x .>= 0
  Opti.subjectTo opti con0
  _ <- Opti.solve opti
  optib <- Opti.new
  xb <- Opti.variable optib
  yb <- Opti.variable optib
  _ <- Opti.parameter optib
  let other = "belonging to a different instance of Opti"
  assertThrows other (Opti.subjectTo optib (x .<= 2))
  assertThrows "decision variable" (Opti.subjectTo optib (x .<= 2))
  assertThrows other (Opti.subjectTo optib (p .<= 2))
  assertThrows "parameter" (Opti.subjectTo optib (p .<= 2))
  dual00 <- Opti.dual opti con0
  assertThrows other (Opti.subjectTo optib (dual00 .<= 2))
  assertThrows "dual variable" (Opti.subjectTo optib (dual00 .<= 2))
  let con = xb .>= 0
  Opti.subjectTo optib con
  dual0 <- Opti.dual optib con
  assertThrows "Dual variables forbidden in this context" (Opti.subjectTo optib (dual0 .>= 2))
  assertThrows "Dual variables forbidden in this context" (Opti.minimize optib dual0)
  Opti.clearConstraints optib
  Opti.minimize optib (yb ** 2)
  dual <- Opti.dual optib con
  ipopt optib
  solb <- Opti.solve optib
  assertThrows "This expression has a dual for a constraint that is not given to Opti" (OptiSol.value solb dual)

testSimple :: IO ()
testSimple = do
  opti <- newOpti
  let eps = 1e-5
  x <- Opti.variable opti
  y <- Opti.variable opti
  let f = (x - 1) ** 2 + (y - 2) ** 2
      valueIs :: OptiSol.OptiSol -> MX -> Double -> IO ()
      valueIs sol e expected = OptiSol.value sol e >>= \r -> checkArrayTol (tol 7) "" r (DM.new expected)
  Opti.minimize opti f
  ipopt opti
  sol0 <- Opti.solve opti
  OptiSol.value sol0 x >>= \r -> checkArray r 1
  OptiSol.value sol0 y >>= \r -> checkArray r 2
  let cases =
        [ (y .>= 2.5, y + eps .>= 2.5, 1, 2.5, Just 1)
        , (y .>= 1.5, y + eps .>= 1.5, 1, 2, Just 0)
        , (2.5 .>= y, 2.5 + eps .>= y, 1, 2, Just 0)
        , (1.5 .>= y, 1.5 + eps .>= y, 1, 1.5, Just 1)
        , (y .<= 2.5, y .<= 2.5 + eps, 1, 2, Just 0)
        , (y .<= 1.5, y .<= 1.5 + eps, 1, 1.5, Just 1)
        , (2.5 .<= y, 2.5 .<= y + eps, 1, 2.5, Just 1)
        , (1.5 .<= y, 1.5 .<= y + eps, 1, 2, Just 0)
        , (y .>= x, y + eps .>= x, 1, 2, Just 0)
        , (y .<= x, y .<= x + eps, 1.5, 1.5, Just 1)
        , (y .<= 0, y .<= eps, 1, 0, Just 4)
        , ((3 .<= y) .<= 4, (3 .<= y + eps) .<= 4, 1, 3, Nothing)
        , (3 .<= (y .<= 4), 3 .<= (y + eps .<= 4), 1, 3, Nothing)
        , (0 .<= (y .<= 1), 0 .<= (y .<= 1 + eps), 1, 1, Nothing)
        , ((0 .<= y) .<= 1, (0 .<= y) .<= 1 + eps, 1, 1, Nothing)
        , ((4 .>= y) .>= 3, (4 .>= y + eps) .>= 3, 1, 3, Nothing)
        , ((1 .>= y) .>= 0, (1 + eps .>= y) .>= 0, 1, 1, Nothing)
          -- opti.bounded(3, y, 4) and opti.bounded(0, y, 1), as chained bounds
        , (3 .<= (y .<= 4), 3 .<= (y + eps .<= 4), 1, 3, Nothing)
        , (0 .<= (y .<= 1), 0 .<= (y + eps .<= 1), 1, 1, Nothing)
        ]
  forM_ (zip [1 :: Int ..] cases) $ \(count, (con, coneps, xs, ys, mul)) -> do
    Opti.clearConstraints opti
    Opti.subjectTo opti con
    sol <- Opti.solve opti
    valueIs sol x xs
    valueIs sol y ys
    dualValue <- Opti.dual opti con >>= OptiSol.value sol
    Opti.clearConstraints opti
    Opti.subjectTo opti coneps
    sol2 <- Opti.solve opti
    f2 <- OptiSol.value sol2 f
    f1 <- OptiSol.value sol f
    let s = negate (C.sign (f2 - f1)) :: DM
    case mul of
      Just m -> checkArrayTol (tol 6) ("case " ++ show count) dualValue (s * DM.new (abs (m :: Double)))
      Nothing -> ok
  forM_ [1.5 .== y, y .== 1.5] $ \con -> do
    Opti.clearConstraints opti
    Opti.subjectTo opti con
    sol <- Opti.solve opti
    valueIs sol x 1
    valueIs sol y 1.5
  Opti.clearConstraints opti
  Opti.subjectTo opti (y .== x)
  _ <- Opti.solve opti
  x3 <- Opti.variableWith opti 3 3 "full"
  _ <- evaluate (C.trace x3 :: MX)
  Opti.clearConstraints opti
  Opti.subjectTo opti (x3 .>= 0)
  assertSwigError (Opti.solve opti)
  x2 <- Opti.variableWith opti 2 1 "full"
  Opti.clearConstraints opti
  Opti.minimize opti ((x2 ! 0 - 1) ** 2 + (x2 ! 1 - 2) ** 2)
  Opti.subjectTo opti (x2 ! 1 .>= x2 ! 0)
  sol <- Opti.solve opti
  OptiSol.value sol x2 >>= \r -> checkArrayTol (tol 7) "" r (DM.new [1, 2 :: Double])
  Opti.clearConstraints opti
  Opti.subjectTo opti (x2 ! 1 .<= x2 ! 0)
  solc <- Opti.solve opti
  OptiSol.value solc x2 >>= \r -> checkArrayTol (tol 7) "" r (DM.new [1.5, 1.5 :: Double])
  Opti.clearConstraints opti
  Opti.subjectTo opti (x2 .<= 0.5)
  sold <- Opti.solve opti
  OptiSol.value sold x2 >>= \r -> checkArrayTol (tol 7) "" r (DM.new [0.5, 0.5 :: Double])

testParametric :: IO ()
testParametric = do
  opti <- newOpti
  x <- Opti.variable opti
  y <- Opti.variable opti
  p <- Opti.parameter opti
  let valueIs :: OptiSol.OptiSol -> MX -> Double -> IO ()
      valueIs sol e expected = OptiSol.value sol e >>= \r -> checkArrayTol (tol 7) "" r (DM.new expected)
  Opti.minimize opti ((x - 1) ** 2 + (y - p) ** 2)
  ipopt opti
  Opti.setValue opti p 2
  sol <- Opti.solve opti
  OptiSol.value sol x >>= \r -> checkArray r 1
  OptiSol.value sol y >>= \r -> checkArray r 2
  Opti.setValue opti p 3
  sol2 <- Opti.solve opti
  OptiSol.value sol2 x >>= \r -> checkArray r 1
  OptiSol.value sol2 y >>= \r -> checkArray r 3
  Opti.minimize opti ((x - 1) ** 2 + (y - 2) ** 2)
  let cases = [(y .>= p, 2.5, 2.5, 1.5, 2), (p .>= y, 2.5, 2, 1.5, 1.5), (y .<= p, 2.5, 2, 1.5, 1.5), (p .<= y, 2.5, 2.5, 1.5, 2)]
  forM_ cases $ \(con, p1, y1, p2, y2) -> do
    Opti.clearConstraints opti
    Opti.subjectTo opti con
    Opti.setValue opti p (DM.new (p1 :: Double))
    s1 <- Opti.solve opti
    valueIs s1 x 1
    valueIs s1 y y1
    Opti.setValue opti p (DM.new (p2 :: Double))
    s2 <- Opti.solve opti
    valueIs s2 x 1
    valueIs s2 y y2
  forM_ [p .== y, y .== p] $ \con -> do
    Opti.clearConstraints opti
    Opti.subjectTo opti con
    Opti.setValue opti p 1.5
    s <- Opti.solve opti
    valueIs s x 1
    valueIs s y 1.5

testSymm :: IO ()
testSymm = do
  opti <- newOpti
  pm <- Opti.variableWith opti 2 2 "symmetric"
  let r = DM.new [[1, 2], [4, 4 :: Double]]
      fOf m = C.sum2 (C.sum1 ((m - MX.new r) ** 2) :: MX) :: MX
      f = fOf pm
      x = head (C.symvar f :: [MX])
  Opti.minimize opti f
  ipopt opti
  sol <- Opti.solve opti
  _ <- evaluate (Function.new "f" [x] [f])
  OptiSol.value sol pm >>= \v' -> checkArray v' (DM.new [[1, 3], [3, 4 :: Double]])
  pm2 <- Opti.variableWith opti 2 2 "full"
  let f2 = fOf pm2
      x2 = head (C.symvar f2 :: [MX])
  Opti.minimize opti f2
  sol2 <- Opti.solve opti
  _ <- evaluate (Function.new "f" [x2] [f2])
  OptiSol.value sol2 pm2 >>= \v' -> checkArray v' r

testSymmParameter :: IO ()
testSymmParameter = do
  opti <- newOpti
  q <- Opti.parameterWith opti 2 2 "symmetric"
  x <- Opti.variableWith opti 2 1 "full"
  Opti.minimize opti (C.bilinWith q x x - C.sum1 x)
  ipopt opti
  let qv = DM.new [[3, 1], [1, 2 :: Double]]
  Opti.setValue opti q qv
  sol <- Opti.solve opti
  OptiSol.value sol q >>= \r -> checkArray r qv
  OptiSol.value sol x >>= \r -> checkArrayTol (tol 6) "" r (C.solve (qv * 2) (DM.onesWith 2 1))
  assertThrows "not even square" (Opti.parameterWith opti 2 3 "symmetric")
  assertThrows "Unknown attribute" (Opti.parameterWith opti 2 2 "foo")

testBroadcast :: IO ()
testBroadcast = do
  opti <- newOpti
  x <- Opti.variableWith opti 3 1 "full"
  let f = C.mtimes (MX.t x) x :: MX
  Opti.minimize opti f
  Opti.subjectTo opti (x ! 0 .>= C.vcat [1, 2, 3 :: MX])
  ipopt opti
  sol <- Opti.solve opti
  OptiSol.value sol (x ! 0) >>= \r -> checkArrayTol (tol 7) "" r 3
  Opti.minimize opti f
  Opti.clearConstraints opti
  Opti.subjectTo opti (x ! 0 .>= C.vcat [x ! 1 + 1, 0.5, 0])
  ipopt opti
  sol2 <- Opti.solve opti
  OptiSol.value sol2 (x ! 0) >>= \r -> checkArrayTol (tol 4) "" r 0.5

testConstraintDimMismatch :: IO ()
testConstraintDimMismatch = do
  opti <- newOpti
  x <- Opti.variableWith opti 5 1 "full"
  p <- Opti.parameterWith opti 1 1 "full"
  q <- Opti.parameterWith opti 1 1 "full"
  Opti.minimize opti (C.dot x x)
  assertThrows "Constraint must contain decision variables." (Opti.subjectTo opti (p .== q))
  assertThrows "Constraint shape mismatch." (Opti.subjectTo opti (x ! 0 .== C.vcat [1, 2, 3 :: MX]))
  assertThrows "Constraint shape mismatch." (Opti.subjectTo opti (C.vcat [1, 2, 3 :: MX] .== x ! 0))

testParametricConstraint :: IO ()
testParametricConstraint = do
  opti <- newOpti
  x <- Opti.variable opti
  p <- Opti.parameter opti
  Opti.setValue opti p (-1)
  Opti.minimize opti ((x - 1) ** 2)
  forM_ [p .<= 0, -inf .<= (p .<= 0), -1 .<= (p .<= 0)] $ \con ->
    assertThrows "Constraint must contain decision variables." (Opti.subjectTo opti con)
  Opti.subjectTo opti (x .<= p + 3)
  ipopt opti
  sol <- Opti.solve opti
  OptiSol.value sol x >>= \r -> checkArrayTol (tol 6) "" r 1
  Opti.ng opti >>= assertEqual "ng" 1

testValue :: IO ()
testValue = do
  opti <- newOpti
  x <- Opti.variable opti
  y <- Opti.variable opti
  z <- Opti.variable opti
  p <- Opti.parameter opti
  q <- Opti.parameter opti
  let g = x - p .>= 0
  Opti.subjectTo opti g
  Opti.minimize opti (x ** 2 + (y - 3) ** 2)
  lam <- Opti.dual opti g
  lamg <- Opti.lamG opti
  let valueWith :: MX -> [MX] -> IO Double
      valueWith e cs = DM.toDouble <$> dvalueWith opti e cs
  valueWith (p ** 3) [p .== 2] >>= assertEqual "p^3" 8
  valueWith (x ** 3) [x .== 2] >>= assertEqual "x^3" 8
  valueWith (x + p) [x .== 2, p .== 3] >>= assertEqual "x+p" 5
  valueWith (lam ** 3) [lamg .== 2] >>= assertEqual "lam^3" 8
  assertThrows "This expression depends on a parameter with unset value" (dvalue opti (p ** 3))
  assertThrows "This action is forbidden since you have not solved" (dvalue opti (x ** 3))
  assertThrows "This action is forbidden since you have not solved" (dvalue opti (lam ** 3))
  Opti.solver opti "ipopt"
  Opti.setValue opti p 2
  _ <- Opti.solve opti
  (DM.toDouble <$> dvalue opti (p ** 2)) >>= assertEqual "p^2" 4
  valueWith (p ** 2) [p .== 3] >>= assertEqual "p^2 at 3" 9
  dvalue opti (x ** 2) >>= \r -> checkArrayTol (tol 5) "" r 4
  dvalueWith opti (x ** 2) [x .== 3] >>= \r -> checkArray r 9
  dvalue opti (lam ** 2) >>= \r -> checkArrayTol (tol 5) "" r 16
  dvalueWith opti (lam ** 2) [lamg .== 1] >>= \r -> checkArrayTol (tol 5) "" r 1
  assertThrows "This expression has symbols that do not appear in the constraints and objective:" (dvalue opti (z ** 3))
  valueWith (z ** 3) [z .== 2] >>= assertEqual "z^3" 8
  assertThrows "This expression depends on a parameter with unset value" (dvalue opti q)

testIntrospection :: IO ()
testIntrospection = do
  opti <- newOpti
  x <- Opti.variable opti
  y <- Opti.variable opti
  z <- Opti.variable opti
  p <- Opti.parameter opti
  Opti.minimize opti ((x - y ** 2) ** 2)
  Opti.subjectTo opti (x + y + p .>= 1)
  Opti.subjectTo opti (z + x .>= 1)
  Opti.solver opti "ipopt"
  Opti.setValue opti p 3
  sol <- Opti.solve opti
  ox <- Opti.x opti
  of_ <- Opti.f opti
  og <- Opti.g opti
  op <- Opti.p opti
  lbg <- Opti.lbg opti >>= OptiSol.value sol
  ubg <- Opti.ubg opti >>= OptiSol.value sol
  pv <- OptiSol.value sol p
  let solver = C.nlpsol "solver" "ipopt" (Map.fromList [("x", ox), ("f", of_), ("g", og), ("p", op)])
  sol2 <- C.orThrow (Function.call solver (Map.fromList [("p", pv), ("lbg", lbg), ("ubg", ubg)]))
  OptiSol.value sol ox >>= checkArray (sol2 Map.! "x")

testMaxIter :: IO ()
testMaxIter = do
  opti <- newOpti
  x <- Opti.variable opti
  Opti.minimize opti ((x - 1) ** 6)
  Opti.solverWith opti "ipopt" Map.empty (dict [("max_iter", v (1 :: Int))])
  assertThrows "Maximum_Iterations_Exceeded" (Opti.solve opti)
  _ <- Opti.solveLimited opti
  Opti.solverWith opti "ipopt" Map.empty (dict [("max_iter", v (1000 :: Int))])
  Opti.subjectTo opti (x .>= 1)
  Opti.subjectTo opti (x .<= -1)
  assertThrows "Infeasible" (Opti.solve opti)
  assertThrows "Infeasible" (Opti.solveLimited opti)

testConic :: IO ()
testConic = do
  requireConic "superscs"
  let options = dict [("eps", v (1e-9 :: Double)), ("do_super_scs", v (1 :: Int)), ("verbose", v (0 :: Int))]
  opti <- Opti.newWith "conic"
  x <- Opti.variable opti
  y <- Opti.variable opti
  forM_ [1, 7] $ \xScale -> forM_ [1, 9] $ \gScale -> do
    Opti.setLinearScale opti x (DM.new (xScale :: Double))
    let h = C.soc (C.vcat [x - 5, y - 7] :: MX) (4 :: MX) :: MX
    Opti.subjectToScaled opti (h .> 0) (DM.new (gScale :: Double))
    Opti.minimize opti (x * 2 + y)
    Opti.solverWith opti "superscs" Map.empty options
    sol <- Opti.solve opti
    res <- OptiSol.value sol (C.vcat [x, y])
    checkArrayTol (tol 7) "conic" res (DM.new [5 - 8 / sqrt 5, 7 - 4 / sqrt 5 :: Double])
    Opti.f opti >>= OptiSol.value sol >>= \r -> checkArrayTol (tol 7) "conic" r (DM.new (10 - 16 / sqrt 5 + 7 - 4 / sqrt 5 :: Double))

testDiscreteLinear :: IO ()
testDiscreteLinear = do
  requireConic "cbc"
  opti <- Opti.newWith "conic"
  x <- Opti.variable opti
  y <- Opti.variable opti
  Opti.minimize opti (x + y)
  Opti.subjectTo opti (y .>= x * 0.5 + 1)
  Opti.subjectTo opti (y .<= x * 2 + 3)
  Opti.setDomain opti x "real"
  Opti.solver opti "cbc"
  sol <- Opti.solve opti
  fReal <- DM.toDouble <$> (Opti.f opti >>= OptiSol.value sol)
  Opti.setDomain opti x "integer"
  sol2 <- Opti.solve opti
  fInteger <- DM.toDouble <$> (Opti.f opti >>= OptiSol.value sol2)
  xInteger <- OptiSol.value sol2 x
  checkArray (DM.new (fromIntegral (round (DM.toDouble xInteger) :: Int) :: Double)) xInteger
  assertBool "integer optimum worse" (fInteger > fReal)

testDiscrete :: IO ()
testDiscrete = do
  requireNlpsol "bonmin"
  opti <- Opti.new
  x <- Opti.variable opti
  y <- Opti.variable opti
  p <- Opti.parameter opti
  Opti.setValue opti p (-1)
  Opti.minimize opti (x ** 2 + y ** 2)
  Opti.subjectTo opti (x + y + p .>= 0)
  Opti.setDomain opti x "real"
  Opti.solver opti "bonmin"
  sol <- Opti.solve opti
  fReal <- DM.toDouble <$> (Opti.f opti >>= OptiSol.value sol)
  Opti.setDomain opti x "integer"
  sol2 <- Opti.solve opti
  fInteger <- DM.toDouble <$> (Opti.f opti >>= OptiSol.value sol2)
  xInteger <- OptiSol.value sol2 x
  checkArray (DM.new (fromIntegral (round (DM.toDouble xInteger) :: Int) :: Double)) xInteger
  assertBool "integer optimum worse" (fInteger > fReal)
  f <- Opti.toFunction opti "f" [p] [x]
  callDM f [-1] >>= checkArray xInteger . head

-- x, y, z with (x - y)^2, x + y >= 1 and z + x >= 1 (with the given constraint scales), initial guess 1, 2, 1
scaleProblem :: Maybe (Double, Double) -> IO (Opti.Opti, MX, MX, MX)
scaleProblem gscales = do
  opti <- newOpti
  x <- Opti.variable opti
  y <- Opti.variable opti
  z <- Opti.variable opti
  Opti.minimize opti ((x - y) ** 2)
  case gscales of
    Nothing -> Opti.subjectTo opti (x + y .>= 1) >> Opti.subjectTo opti (z + x .>= 1)
    Just (a, b) -> Opti.subjectToScaled opti (x + y .>= 1) (DM.new a) >> Opti.subjectToScaled opti (z + x .>= 1) (DM.new b)
  Opti.setInitial opti x 1
  Opti.setInitial opti y 2
  Opti.setInitial opti z 1
  return (opti, x, y, z)

testLinearScale :: IO ()
testLinearScale = do
  (opti, _, _, _) <- scaleProblem Nothing
  Opti.solverWith opti "ipopt" (dumpOptions ["nlp_f", "nlp_grad_f", "nlp_jac_g"]) Map.empty
  sol <- Opti.solve opti
  xSolUnscaled <- Opti.x opti >>= OptiSol.value sol
  xu <- DM.fromFile "nlp_f.000000.in.x.mtx"
  fu <- DM.fromFile "nlp_f.000000.out.f.mtx"
  gu <- DM.fromFile "nlp_grad_f.000000.out.grad_f_x.mtx"
  ju <- DM.fromFile "nlp_jac_g.000000.out.jac_g_x.mtx"
  (opti2, x2, y2, z2) <- scaleProblem Nothing
  Opti.setLinearScale opti2 x2 10
  Opti.setLinearScaleWith opti2 y2 5 1
  Opti.setLinearScaleWith opti2 z2 3 1
  Opti.solverWith opti2 "ipopt" (dumpOptions ["nlp_f", "nlp_grad_f"]) Map.empty
  sol2 <- Opti.solve opti2
  xSolScaled <- Opti.x opti2 >>= OptiSol.value sol2
  xs <- DM.fromFile "nlp_f.000000.in.x.mtx"
  fs <- DM.fromFile "nlp_f.000000.out.f.mtx"
  gs <- DM.fromFile "nlp_grad_f.000000.out.grad_f_x.mtx"
  checkArray ((xu - DM.new [0, 1, 1 :: Double]) / DM.new [10, 5, 3 :: Double]) xs
  checkArray fu fs
  checkArray xSolScaled xSolUnscaled
  checkArray (gu * DM.new [10, 5, 3 :: Double]) gs
  (opti3, _, _, _) <- scaleProblem (Just (10, 3))
  Opti.solverWith opti3 "ipopt" (dumpOptions ["nlp_f", "nlp_jac_g"]) Map.empty
  sol3 <- Opti.solve opti3
  _ <- Opti.x opti3 >>= OptiSol.value sol3
  js <- DM.fromFile "nlp_jac_g.000000.out.jac_g_x.mtx"
  checkArray xSolScaled xSolUnscaled
  checkArray (js !. (0, all_) * 10) (ju !. (0, all_))
  checkArray (js !. (1, all_) * 3) (ju !. (1, all_))

linearScaleColumns :: Bool -> IO ()
linearScaleColumns chained = do
  let build = do
        opti <- newOpti
        x <- Opti.variable opti
        y <- Opti.variable opti
        z <- Opti.variable opti
        Opti.minimize opti ((x - y - z) ** 2)
        if chained
          then Opti.subjectTo opti (z - 3 .<= (C.vcat [x, y] .<= z + 3))
          else Opti.subjectTo opti (z - 3 .<= C.vcat [x, y]) >> Opti.subjectTo opti (C.vcat [x, y] .<= z + 3)
        Opti.setInitial opti x 1
        Opti.setInitial opti y 2
        Opti.setInitial opti z 1
        return (opti, x, y, z)
  (opti, _, _, _) <- build
  Opti.solverWith opti "ipopt" (dumpOptions ["nlp_f", "nlp_grad_f", "nlp_jac_g"]) Map.empty
  sol <- Opti.solve opti
  xSolUnscaled <- Opti.x opti >>= OptiSol.value sol
  ju <- DM.fromFile "nlp_jac_g.000000.out.jac_g_x.mtx"
  (opti2, x, y, z) <- build
  Opti.setLinearScale opti2 x 10
  Opti.setLinearScaleWith opti2 y 5 1
  Opti.setLinearScaleWith opti2 z 3 1
  Opti.solverWith opti2 "ipopt" (dumpOptions ["nlp_f", "nlp_jac_g"]) Map.empty
  sol2 <- Opti.solve opti2
  xSolScaled <- Opti.x opti2 >>= OptiSol.value sol2
  js <- DM.fromFile "nlp_jac_g.000000.out.jac_g_x.mtx"
  checkArray xSolScaled xSolUnscaled
  checkArray (js !. (all_, 0)) (ju !. (all_, 0) * 10)
  checkArray (js !. (all_, 1)) (ju !. (all_, 1) * 5)
  checkArray (js !. (all_, 2)) (ju !. (all_, 2) * 3)

testDetectSimpleBounds :: IO ()
testDetectSimpleBounds = do
  refv <- newIORef (Map.empty :: Map.Map String DM)
  forM_ [Nothing, Just 1, Just 9] $ \scaleX -> forM_ [Nothing, Just 1, Just 100] $ \scaleG -> forM_ [False, True] $ \detect -> do
    opti <- newOpti
    x <- Opti.variable opti
    y <- Opti.variable opti
    z <- Opti.variable opti
    forM_ scaleX $ \s -> Opti.setLinearScale opti x (DM.new (s :: Double))
    forM_ [x, y, z] $ \e -> Opti.setInitial opti e 12
    case scaleG of
      Nothing -> Opti.subjectTo opti (-5 .<= (x .<= 7))
      Just s -> Opti.subjectToScaled opti (-5 .<= (x .<= 7)) (DM.new (s :: Double))
    Opti.subjectTo opti (-3 .<= (-y .<= 2))
    Opti.subjectTo opti (-2 .<= (-y .<= 1))
    Opti.subjectTo opti (-3 .<= (z * (-0.3) .<= 2))
    Opti.subjectTo opti (-1 .<= (z * (-0.3) .<= 0))
    Opti.subjectTo opti (-4 .<= (x .<= 6))
    Opti.minimize opti ((x - 10) ** 2 + (y - 10) ** 2 + (z - 10) ** 2)
    Opti.solverWith opti "ipopt" (dict [("detect_simple_bounds", v detect)]) Map.empty
    sol <- Opti.solve opti
    forM_ [("f", Opti.f), ("g", Opti.g), ("lbg", Opti.lbg), ("ubg", Opti.ubg), ("lam_g", Opti.lamG)] $ \(k, get) -> do
      val <- get opti >>= OptiSol.value sol
      if isNothing scaleX && isNothing scaleG && not detect
        then modifyIORef refv (Map.insert k val)
        else readIORef refv >>= \m -> checkArrayTol (tol 6) k (m Map.! k) val

testIpoptCustomJac :: IO ()
testIpoptCustomJac = do
  requireNlpsol "ipopt"
  forM_ [DM.new [1, 1, 1 :: Double], DM.new [7, 0.11, 0.13 :: Double]] $ \xScale ->
    forM_ [DM.new [0, 0, 0 :: Double], DM.new [1, 2, 3 :: Double]] $ \xOff ->
      forM_ [DM.new [1, 1 :: Double], DM.new [3, 5 :: Double]] $ \gScale ->
        forM_ [1, 1.7] $ \fScale ->
          forM_ [True, False] $ \scaleHelper -> do
            let build = do
                  opti <- Opti.new
                  x <- Opti.variable opti
                  y <- Opti.variable opti
                  w <- Opti.variable opti
                  Opti.setLinearScaleWith opti x (xScale ! 0) (xOff ! 0)
                  Opti.setLinearScaleWith opti y (xScale ! 1) (xOff ! 1)
                  Opti.setLinearScaleWith opti w (xScale ! 2) (xOff ! 2)
                  Opti.minimizeWith opti ((1 - x) ** 2 + w ** 2 * 100) fScale
                  Opti.subjectToScaled opti (y - x ** 2 - w .== 0) (gScale ! 0)
                  Opti.subjectToScaled opti (w ** 2 - y .== 7) (gScale ! 1)
                  return opti
            opti0 <- build
            Opti.solver opti0 "ipopt"
            _ <- Opti.solve opti0
            refSolver <- dbg opti0 >>= OptiAdvanced.casadiSolver
            opti <- build
            ox <- Opti.x opti
            op <- Opti.p opti
            og <- Opti.g opti
            of_ <- Opti.f opti
            lamg <- Opti.lamG opti
            xls <- Opti.xLinearScale opti
            xlo <- Opti.xLinearScaleOffset opti
            gls <- Opti.gLinearScale opti
            let unscale = ox * MX.new xls + MX.new xlo
            jacCustom <-
              if scaleHelper
                then Opti.scaleHelper opti (Function.named "nlp_jac_g" [ox, op] [og, C.jacobian og ox :: MX] ["x", "p"] ["g", "jac_g_x"])
                else do
                  let gs = og / MX.new gls
                  return $ Function.named "nlp_jac_g" [ox, op]
                    (C.substituteList [gs, C.mtimes (C.jacobian gs ox :: MX) (C.diag (MX.new xls) :: MX) :: MX] [ox] [unscale] :: [MX])
                    ["x", "p"] ["g", "jac_g_x"]
            Opti.solverWith opti "ipopt" (dict [("cache", v (dict [("nlp_jac_g", v jacCustom)]))]) Map.empty
            -- as the bare except in Python
            _ <- try (Opti.solve opti) :: IO (Either C.SwigError OptiSol.OptiSol)
            solver <- dbg opti >>= OptiAdvanced.casadiSolver
            checkFunctionLight (Function.getFunctionWith refSolver "nlp_jac_g") (Function.getFunctionWith solver "nlp_jac_g") [DM.new [0.11, 0.3, 0.7 :: Double], 0]
            lamF <- MX.sym "lam_f"
            let symmetric = dict [("symmetric", v True)]
            hessCustom <-
              if scaleHelper
                then do
                  let lag = lamF * of_ + C.dot lamg og
                      h = C.jacobianWith (C.gradient lag ox :: MX) ox symmetric :: MX
                  Opti.scaleHelper opti (Function.named "nlp_hess_l" [ox, op, lamF, lamg] [C.triu h :: MX] ["x", "p", "lam_f", "lam_g"] ["triu_hess_gamma_x_x"])
                else do
                  let lag = lamF * of_ / MX.new (DM.new fScale) + C.dot lamg (og / MX.new gls)
                      h = C.mtimes (C.jacobianWith (C.gradient lag ox :: MX) ox symmetric :: MX) (MX.new (C.diag xls ** 2 :: DM)) :: MX
                  return (Function.new "nlp_hess_l" [ox, op, lamF, lamg] [C.substitute (C.triu h :: MX) ox unscale :: MX])
            checkFunctionLight (Function.getFunctionWith refSolver "nlp_hess_l") hessCustom [DM.new [0.11, 0.3, 0.7 :: Double], 0, 3, 17]

testScaling :: IO ()
testScaling = do
  refs <- newIORef Nothing
  forM_ [1, 100] $ \xScale -> forM_ [1, 37] $ \gScale -> forM_ [1, 11] $ \fScale -> do
    opti <- newOpti
    x <- Opti.variable opti
    y <- Opti.variable opti
    _ <- Opti.variable opti
    Opti.setLinearScale opti x (DM.new (xScale :: Double))
    Opti.minimizeWith opti ((1 - x) ** 2 + (y - x ** 2) ** 2 * 100) fScale
    let myG = x ** 2 + y ** 2 .== 1
    Opti.subjectToScaled opti myG (DM.new (gScale :: Double))
    Opti.solverWith opti "ipopt" (dict [("ipopt.print_level", v (0 :: Int)), ("print_time", v False)]) Map.empty
    sol <- Opti.solve opti
    ox <- Opti.x opti
    of_ <- Opti.f opti
    og <- Opti.g opti
    lamg <- Opti.lamG opti
    dualG <- Opti.dual opti myG
    lbgE <- Opti.lbg opti
    vals <- mapM (OptiSol.value sol) [of_, og, ox, lamg, C.gradient of_ ox, C.jacobian og ox, dualG, lbgE]
    r <- readIORef refs
    case r of
      Nothing -> writeIORef refs (Just vals)
      Just ref -> forM_ (zip3 [0 :: Int ..] ref vals) $ \(i, a, b) ->
        checkArrayTol (if i `elem` [3, 4, 5, 6] then tol 6 else 1e-10) ("quantity " ++ show i) a b
    lagGrad <- OptiSol.value sol (C.gradient (of_ + C.dot lamg og) ox :: MX)
    OptiSol.value sol x >>= \val -> checkArrayTol (tol 6) "" val 0.78641515
    checkArrayTol (tol 6) "" lagGrad (DM.new [0, 0 :: Double])

testDual :: IO ()
testDual = do
  requireConic "highs"
  results <- forM ["nlp", "conic"] $ \t -> do
    when (t == "nlp") (requireNlpsol "ipopt")
    opti <- Opti.newWith t
    x <- Opti.variable opti
    y <- Opti.variable opti
    z <- Opti.variable opti
    Opti.minimize opti (x ** 2 + y ** 2 + z ** 2)
    let g1 = x * 2 + y * 3 + 4 .<= 0
        g2 = x * 7 + z * 3 + 6 .== 0
    Opti.subjectTo opti g1
    Opti.subjectTo opti g2
    Opti.solver opti (if t == "conic" then "highs" else "ipopt")
    sol <- Opti.solve opti
    ox <- Opti.x opti
    lamg <- Opti.lamG opti
    d1 <- Opti.dual opti g1
    d2 <- Opti.dual opti g2
    mapM (OptiSol.value sol) [ox, lamg, d1, d2]
  forM_ (zip3 ["x", "lam_g", "g1", "g2"] (results !! 1) (head results)) $ \(k, a, b) -> checkArrayTol (tol 6) k a b

testDualSoc :: IO ()
testDualSoc = do
  requireConic "superscs"
  opti <- Opti.newWith "conic"
  x <- Opti.variable opti
  y <- Opti.variable opti
  z <- Opti.variable opti
  let h = C.soc (C.vcat [x - 5, y - 7] :: MX) (4 :: MX) :: MX
  Opti.subjectTo opti (h .> 0)
  Opti.subjectTo opti (x + y * 2 + z * 3 + 3 .== 0)
  Opti.minimize opti (x * 2 + y)
  Opti.solverWith opti "superscs" (dict [("superscs", v (dict [("eps", v (1e-9 :: Double)), ("do_super_scs", v (1 :: Int)), ("verbose", v (0 :: Int))]))]) Map.empty
  sol <- Opti.solve opti
  forM_ [Opti.f, Opti.x, Opti.lamG] $ \get -> get opti >>= OptiSol.value sol >>= print

testValueSx :: IO ()
testValueSx = do
  opti <- Opti.new
  Opti.value opti (SX.new (3 :: Double)) >>= \r -> checkArray r 3
  z <- SX.sym "z"
  assertThrows "Opti works with MX" (Opti.value opti z)

testSubjectToUnknown :: IO ()
testSubjectToUnknown = do
  opti <- Opti.new
  x <- Opti.variable opti
  y <- Opti.variable opti
  assertThrows "Constraint type unknown" (Opti.subjectTo opti (x + y))

testDescribeRange :: IO ()
testDescribeRange = do
  opti <- Opti.new
  x <- Opti.variable opti
  y <- Opti.variable opti
  Opti.minimize opti (x ** 2 + y ** 2)
  d <- dbg opti
  assertThrows "Index 5 out of range for 2 decision variables" (OptiAdvanced.xDescribe d 5)
  assertThrows "Index 0 out of range for 0 constraints" (OptiAdvanced.gDescribe d 0)

testIssue4020 :: IO ()
testIssue4020 =
  forM_ [\x y -> x ** 2 - y .== 0, \x y -> 0 .== x ** 2 - y, \x y -> x ** 2 .== y, \x y -> y .== x ** 2 :: MX] $ \constrFun -> do
    opti <- newOpti
    x <- Opti.variable opti
    y <- Opti.variable opti
    Opti.minimize opti y
    let constr = constrFun x y
    Opti.subjectTo opti constr
    Opti.solver opti "ipopt"
    sol <- Opti.solve opti
    dualOpti <- Opti.dual opti constr >>= OptiSol.value sol
    dualAll <- Opti.lamG opti >>= OptiSol.value sol
    checkArray dualOpti dualAll

testStacktrace :: IO ()
testStacktrace = do
  opti <- Opti.new
  x <- Opti.variable opti
  p <- Opti.parameterWith opti 2 1 "full"
  let g = x .>= 1
  Opti.subjectTo opti g
  Opti.subjectToListWith opti [x .<= 3] Map.empty
  -- WART: the C# test finds its own method and file name in user_dict(e)["stacktrace"]; casadi records the
  -- frames of the host language only where the interface passes them (Python, C#), and the Haskell interface
  -- does not, so only the presence of the user_dict is checked
  forM_ [x, p, g] $ \e -> Opti.userDict opti e >>= \_ -> ok
  Opti.ng opti >>= assertEqual "ng" 2
  Opti.clearConstraints opti
  Opti.ng opti >>= assertEqual "ng" 0

tests :: [Test]
tests =
  [ test "Optistack.conic_qrqp" testConicQrqp
  , test "Optistack.lookup" testLookup
  , test "Optistack.n" (nProblem False >>= checkN)
  , test "Optistack.subject_to_list" (nProblem True >>= checkN)
  , test "Optistack.sol_opti" (nProblem False >>= solOpti >>= Opti.nx >>= \_ -> ok)
  , test "Optistack.to_function" testToFunction
  , test "Optistack.dual_ipopt" (nProblem False >>= \_ -> ok)
    -- isinstance(sol.value(DM.eye(3)), csc_matrix) is python-only (scipy)
  , test "Optistack.sparse" (sparseProblem >>= \(o, _, _) -> assertNoThrow (Opti.solve o))
  , test "Optistack.structure" testStructure
  , test "Optistack.warmstart" testWarmstart
  , test "Optistack.set_value_expr" testSetValueExpr
  , test "Optistack.shapes" testShapes
  , test "Optistack.symb_boundedshapes" testSymbBoundedShapes
  , test "Optistack.symb_parametric" testSymbParametric
  , test "Optistack.callback" testCallback
  , test "Optistack.debug_value" testDebugValue
  , test "Optistack.print" testPrint
  , test "Optistack.flow" testFlow
  , test "Optistack.simple" testSimple
  , test "Optistack.parametric" testParametric
  , test "Optistack.symm" testSymm
  , test "Optistack.symm_parameter" testSymmParameter
  , test "Optistack.broadcast" testBroadcast
  , test "Optistack.constraint_dim_mismatch" testConstraintDimMismatch
  , test "Optistack.parametric_constraint" testParametricConstraint
  , test "Optistack.value" testValue
  , test "Optistack.introspection" testIntrospection
  , test "Optistack.max_iter" testMaxIter
  , test "Optistack.conic" testConic
  , test "Optistack.discrete_linear" testDiscreteLinear
  , test "Optistack.discrete" testDiscrete
  , test "Optistack.linear_scale" testLinearScale
  , test "Optistack.linear_scale2" (linearScaleColumns False)
  , test "Optistack.linear_scale3" (linearScaleColumns True)
  , test "Optistack.detect_simple_bounds" testDetectSimpleBounds
  , test "Optistack.ipopt_custom_jac" testIpoptCustomJac
  , test "Optistack.scaling" testScaling
  , test "Optistack.dual" testDual
  , test "Optistack.dual_soc" testDualSoc
  , test "Optistack.value_sx" testValueSx
  , test "Optistack.subject_to_unknown" testSubjectToUnknown
    -- optisol_no_debug checks with reflection that OptiSol has no debug member: in Haskell the module
    -- Casadi.OptiSol exporting no debug is a compile-time fact
  , test "Optistack.describe_range" testDescribeRange
  , test "Optistack.issue4020" testIssue4020
  , test "Optistack.stacktrace" testStacktrace
  ]
