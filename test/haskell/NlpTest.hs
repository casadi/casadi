-- | Port of test/dotnet/NlpTest.cs (test/python/nlp.py)
module NlpTest (tests) where

import CasadiTest
import qualified Casadi as C
import qualified Casadi.DM as DM
import qualified Casadi.SX as SX
import qualified Casadi.MX as MX
import qualified Casadi.Function as Function
import qualified Casadi.Callback as Callback
import qualified Casadi.Callback.Impl as Impl
import qualified Casadi.Opti as Opti
import qualified Casadi.Sparsity as Sparsity
import qualified Casadi.CasadiMeta as CasadiMeta
import Casadi (DM, MX, SX, Value, (.<=), (.==), (.>))
import Control.Exception (AsyncException (UserInterrupt), SomeException, evaluate, throwIO, try)
import Control.Monad (forM_, unless, when)
import Data.IORef
import Data.List (isInfixOf)
import System.Posix.IO (stdOutput)
import qualified Data.Map.Strict as Map
import Data.Maybe (fromMaybe)
import System.Environment (lookupEnv)
import System.IO.Unsafe (unsafePerformIO)

inf :: Double
inf = 1 / 0

v :: C.ToValue a => a -> Value
v = C.toValue

dict :: [(String, Value)] -> Map.Map String Value
dict = Map.fromList

-- | One row of the solver table
data S = S {sname :: String, sopts :: Map.Map String Value, sdiscrete :: Bool}

instance Show S where
  show s = sname s ++ " " ++ show (sopts s)

-- | Python: s in str(solver_options)
sin_ :: String -> S -> Bool
sin_ k s = k `isInfixOf` show (sopts s)

enabled :: String -> Bool -> Bool
enabled skipVar avail = avail && unsafePerformIO (fmap (== Nothing) (lookupEnv skipVar))

dbl :: Double -> Value
dbl = v

int :: Int -> Value
int = v

-- Commercial or unlicensed plugins (worhp, knitro, snopt, conopt) and madnlp/fatrop/ccopt are left out
{-# NOINLINE solvers #-}
solvers :: [S]
solvers = concat
  [ [ S "uno" (dict [("print_time", v False), ("uno", v u)]) False
    | enabled "SKIP_UNO_TESTS" (C.hasNlpsol "uno")
    , u <- [ dict [("preset", v "ipopt"), ("primal_tolerance", dbl 1e-8), ("dual_tolerance", dbl 1e-8)]
           , dict [("preset", v "funnelsqp"), ("primal_tolerance", dbl 1e-8), ("dual_tolerance", dbl 1e-8)]
           , dict [("preset", v "filtersqp"), ("primal_tolerance", dbl 1e-8), ("dual_tolerance", dbl 1e-8)]
           , dict [("preset", v "filtersqp"), ("primal_tolerance", dbl 1e-8), ("dual_tolerance", dbl 1e-8), ("hessian_model", v "LBFGS")] ] ]
  , if enabled "SKIP_IPOPT_TESTS" (C.hasNlpsol "ipopt")
      then [ S "ipopt" (dict [("print_time", v False), ("ipopt", v (dict [("tol", dbl 1e-10), ("derivative_test", v "second-order"), ("print_level", int 0)]))]) False
           , S "ipopt" (dict [("print_time", v False), ("ipopt", v (dict [("tol", dbl 1e-10), ("derivative_test", v "first-order"),
                                                                            ("hessian_approximation", v "limited-memory"), ("print_level", int 0)]))]) False ]
      else []
  , if enabled "SKIP_IPOPT_TESTS" (C.hasNlpsol "ipopt" && C.hasNlpsol "sqpmethod")
      then let q = dict [("nlpsol", v "ipopt"), ("nlpsol_options", v (dict [("ipopt.tol", dbl 1e-12), ("ipopt.tiny_step_tol", dbl 1e-20),
                          ("ipopt.fixed_variable_treatment", v "make_constraint"), ("ipopt.print_level", int 0), ("print_time", v False)]))]
           in [ S "sqpmethod" (dict [("qpsol", v "nlpsol"), ("qpsol_options", v q), ("print_header", v False), ("print_iteration", v True), ("print_time", v False)]) False
              , S "sqpmethod" (dict [("qpsol", v "nlpsol"), ("qpsol_options", v q), ("hessian_approximation", v "limited-memory"), ("tol_du", dbl 1e-10),
                                     ("tol_pr", dbl 1e-10), ("min_step_size", dbl 1e-14), ("print_header", v False), ("print_iteration", v True),
                                     ("print_time", v False), ("max_iter", int 55)]) False ]
      else []
  , if enabled "SKIP_QRQP_TESTS" (C.hasConic "qrqp" && C.hasNlpsol "sqpmethod")
      then let q = v (dict [("print_iter", v False), ("print_header", v False), ("error_on_fail", v False)])
               base = [("qpsol", v "qrqp"), ("qpsol_options", q), ("print_header", v False), ("print_time", v False)]
           in [ S "sqpmethod" (dict (("print_iteration", v False) : base)) False
              , S "sqpmethod" (dict (("max_iter_ls", int 0) : ("print_iteration", v False) : base)) False
              , S "sqpmethod" (dict ([("convexify_strategy", v "regularize"), ("max_iter", int 500), ("print_iteration", v True),
                                      ("tol_du", dbl 1e-8), ("min_step_size", dbl 1e-12)] ++ base)) False ]
      else []
  , [ S "sqpmethod" (dict [("qpsol", v "daqp"), ("hessian_approximation", v "limited-memory"), ("tol_du", dbl 1e-10), ("tol_pr", dbl 1e-10),
                           ("min_step_size", dbl 1e-14), ("max_iter", int 55), ("print_header", v False), ("print_iteration", v True),
                           ("print_time", v False), ("qpsol_options", v (dict [("print_problem", v True), ("print_out", v True)]))]) False
    | enabled "SKIP_DAQP_TESTS" (C.hasConic "daqp" && C.hasNlpsol "sqpmethod") ]
  , [ S "bonmin" (dict []) True | enabled "SKIP_BONMIN_TESTS" (C.hasNlpsol "bonmin") ]
  ]

col :: [Double] -> DM
col = DM.new

dd :: Double -> DM
dd = DM.new

row :: [Double] -> DM
row xs = DM.new [xs]

rep :: Double -> Int -> DM
rep x n = col (replicate n x)

inp :: [(String, DM)] -> Map.Map String DM
inp = Map.fromList

call :: Function.Function -> Map.Map String DM -> IO (Map.Map String DM)
call f m = C.orThrow (Function.call f m)

(!) :: Map.Map String a -> String -> a
m ! k = fromMaybe (error ("no output " ++ k)) (Map.lookup k m)

el :: DM -> Int -> Double
el x k = DM.nonzeros (C.densify x :: DM) !! k

stat :: Function.Function -> String -> IO Value
stat f k = (Map.! k) <$> Function.stats f

success :: Function.Function -> IO Bool
success f = (== C.VBool True) <$> stat f "success"

statStr :: Function.Function -> String -> IO String
statStr f k = stat f k >>= \x -> return $ case x of
  C.VString s -> s
  _ -> show x

iterCount :: Function.Function -> IO Int
iterCount f = stat f "iter_count" >>= \x -> case x of
  C.VInt k -> return k
  _ -> assertBool ("iter_count: " ++ show x) False >> return 0

-- | helpers.py assertAlmostEqual: places after scaling large values
almost :: Double -> Double -> Int -> String -> IO ()
almost first second places msg
  | isNaN first && isNaN second = ok
  | first == second = ok
  | otherwise = do
      let n0 = max (abs first) (abs second)
          n = if n0 > 1e3 then 10 ** fromIntegral (floor (logBase 10 n0) :: Int) else 1
          diff = abs (first / n - second / n)
      assertBool (msg ++ " " ++ show first ++ " <-> " ++ show second ++ " (places=" ++ show places ++ ")")
        (fromIntegral (round (diff * 10 ^^ places) :: Integer) == (0 :: Double))

-- | helpers.py checkarray with digits
chk :: DM -> DM -> Int -> String -> IO ()
chk a b digits msg = do
  assertEqual (msg ++ ": size1") (DM.size1 b) (DM.size1 a)
  assertEqual (msg ++ ": size2") (DM.size2 b) (DM.size2 a)
  forM_ (zip (fullDM a) (fullDM b)) $ \(ra, rb) -> forM_ (zip ra rb) $ \(x, y) ->
    almost x y digits (msg ++ " evaluation error\n" ++ show a ++ "\n" ++ show b)

nlpSX :: [(String, SX)] -> Map.Map String SX
nlpSX = Map.fromList

nlpMX :: [(String, MX)] -> Map.Map String MX
nlpMX = Map.fromList

solverFor :: S -> Map.Map String SX -> Function.Function
solverFor s nlp = C.nlpsolWith "mysolver" (sname s) nlp (sopts s)

solverForMX :: S -> Map.Map String MX -> Function.Function
solverForMX s nlp = C.nlpsolWith "mysolver" (sname s) nlp (sopts s)

with :: S -> [(String, Value)] -> Map.Map String Value
with s kv = Map.union (dict kv) (sopts s)

notBonmin :: S -> IO () -> IO ()
notBonmin s act = unless ("bonmin" `isInfixOf` sname s) act

rosen :: Floating a => a -> a -> a -> a
rosen a x y = (a - x) ** 2 + 100 * (y - x ** 2) ** 2

-- | Positional inputs from a dict, missing ones at their defaults (Function::convert_in)
positional :: Function.Function -> Map.Map String DM -> [DM]
positional f m = Function.convertIn f m

-- | helpers.py checkfunction_light: repeated evaluation agrees
checkLight :: Function.Function -> Function.Function -> [DM] -> Int -> String -> IO ()
checkLight trial solution inputs digits msg = forM_ [1 :: Int, 2] $ \_ -> do
  a <- C.orThrow (Function.call trial inputs)
  b <- C.orThrow (Function.call solution inputs)
  assertEqual msg (Function.nOut solution) (Function.nOut trial)
  forM_ (zip3 [0 :: Int ..] a b) $ \(i, x, y) ->
    unless (Sparsity.isEmpty (Function.sparsityOut trial i) || Sparsity.isEmpty (Function.sparsityOut solution i)) $
      chk x y digits (msg ++ ": output(" ++ show i ++ ")")

checkSerialize :: Function.Function -> Map.Map String DM -> IO ()
checkSerialize f inputs = do
  let f2 = Function.deserialize (Function.serializeWith f (dict [("debug", v True)]))
  a <- call f inputs
  b <- call f2 inputs
  assertEqual "name_out" (Function.nameOut f) (Function.nameOut f2)
  forM_ (Function.nameOut f) $ \k -> chk (a ! k) (b ! k) 16 k

-- Constrained rosenbrock reference (test_warmstart, test_IPOPTrhb2_gen, ...)
cR :: Double
cR = 4.56748075136258e-02

xR :: [Double]
xR = [7.86415156987791e-01, 6.17698316967954e-01]

-- Shared body of test_IPOPTrhb2_gen and friends
rhb2Checks :: S -> Map.Map String DM -> IO ()
rhb2Checks s out = do
  almost (el (out ! "f") 0) cR 5 (sname s)
  almost (el (out ! "x") 0) (xR !! 0) 5 (sname s)
  almost (el (out ! "x") 1) (xR !! 1) 5 (sname s)
  notBonmin s $ do
    almost (el (out ! "lam_x") 0) 0 8 (sname s)
    almost (el (out ! "lam_x") 1) 0 8 (sname s)
  unless (sname s `elem` ["bonmin", "sleqp"]) $ almost (el (out ! "lam_g") 0) 0.12149655447670 6 (sname s)

tests :: [Test]
tests =
  [ test "Nlp.test_affine_constant_terms" $ do
      x <- SX.sym "x"
      forM_ solvers $ \s -> do
        let o = if sname s == "bonmin" then with s [("calc_g", v True)] else sopts s
            mk nlp = C.nlpsolWith "mysolver" (sname s) (nlpSX nlp) o
        out <- call (mk [("x", x), ("f", 2 * x + 7)]) (inp [("x0", 0), ("lbx", -10), ("ubx", 10)])
        chk (out ! "x") (col [-10]) 6 (show s)
        chk (out ! "f") (col [-13]) 6 (show s)
        out2 <- call (mk [("x", x), ("f", (x - 3) ** 2), ("g", x + 5)]) (inp [("x0", 0), ("lbg", 0), ("ubg", 0)])
        chk (out2 ! "x") (col [-5]) 6 (show s)
        chk (out2 ! "g") (col [0]) 6 (show s)
        out3 <- call (mk [("x", x), ("f", (x - 3) ** 2), ("g", x + 5)]) (inp [("x0", 0), ("lbg", 0), ("ubg", 1)])
        chk (out3 ! "x") (col [-4]) 6 (show s)
        chk (out3 ! "g") (col [1]) 6 (show s)
  , test "Nlp.test_nonregular_point" $ do
      x <- SX.sym "x"
      forM_ solvers $ \s -> do
        let solver = solverFor s (nlpSX [("x", x), ("f", (x + 1) ** 2), ("g", sqrt x)])
        _ <- try (call solver (inp [("lbx", col [-1000]), ("ubx", col [1000]), ("lbg", col [-1000]), ("ubg", col [1000]), ("x0", 1e-4)])) :: IO (Either SomeException (Map.Map String DM))
        unless (sname s `elem` ["ipopt", "bonmin", "uno"]) $ statStr solver "unified_return_status" >>= assertEqual (show s) "SOLVER_RET_NAN"
        success solver >>= assertBool (show s) . not
      forM_ solvers $ \s -> do
        let solver = solverFor s (nlpSX [("x", x), ("f", x ** 2), ("g", sqrt x)])
            i = inp [("lbx", col [-10]), ("ubx", col [10]), ("lbg", col [-2]), ("ubg", col [2]), ("x0", -2)]
        _ <- try (call solver i >> call solver i) :: IO (Either SomeException (Map.Map String DM))
        unless (sname s `elem` ["ipopt", "bonmin"]) $ statStr solver "unified_return_status" >>= assertEqual (show s) "SOLVER_RET_NAN"
        success solver >>= assertBool (show s) . not
  , test "Nlp.test_iteration_interrupt" $ do
      -- Python raises KeyboardInterrupt in the callback; Haskell's counterpart is UserInterrupt (an async exception)
      interrupt <- Impl.fromImpl Impl.defImpl {Impl.eval = Just (\_ -> throwIO UserInterrupt)}
      Callback.constructWith interrupt "interrupt" (dict [("enable_fd", v True)])
      x <- MX.sym "x"
      let nlp = nlpMX [("x", x), ("f", C.apply1 interrupt [x]), ("g", x)]
      forM_ solvers $ \s -> do
        let solver = C.nlpsolWith "solver" (sname s) nlp (with s [("error_on_fail", v True)])
        assertInAnyOutput "KeyboardInterrupt" (call solver (inp [("lbg", -5), ("ubg", 5)]))
  , test "Nlp.test_eval_interrupt_stops_ipopt" $ do
      requireNlpsol "ipopt"
      n <- newIORef (0 :: Int)
      f <- Impl.fromImpl Impl.defImpl
        { Impl.eval = Just $ \[a] -> do
            k <- atomicModifyIORef' n (\k -> (k + 1, k + 1))
            when (k >= 3) $ throwIO UserInterrupt
            return [(a - 1) ** 2]
        }
      Callback.constructWith f "counter" (dict [("enable_fd", v True)])
      x <- MX.sym "x"
      let solver = C.nlpsolWith "solver" "ipopt" (nlpMX [("x", x), ("f", C.apply1 f [x])])
                     (dict [("print_time", v False), ("ipopt.print_level", int 0), ("ipopt.sb", v "yes"), ("ipopt.hessian_approximation", v "limited-memory")])
      _ <- call solver (inp [("x0", 5)])
      statStr solver "return_status" >>= assertEqual "return_status" "NonIpopt_Exception_Thrown"
      readIORef n >>= assertEqual "evaluations" 3
  , test "Nlp.test_discrete" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      let nlp = nlpSX [("x", C.vcat [x, y]), ("f", rosen 1.4 x y)]
          i = inp [("lbx", rep (-10) 2), ("ubx", rep 10 2)]
      forM_ (filter sdiscrete solvers) $ \s -> do
        let solver = C.nlpsolWith "mysolver" (sname s) nlp (with s [("discrete", v [True, False])])
        out <- call solver i
        success solver >>= assertBool "success"
        almost (el (out ! "f") 0) 0.16 10 (sname s)
        almost (el (out ! "x") 0) 1 6 (sname s)
        almost (el (out ! "x") 1) 1 6 (sname s)
        checkSerialize solver i
        let solver2 = C.nlpsolWith "mysolver" (sname s) nlp (with s [("discrete", v [False, True])])
        out2 <- call solver2 i
        success solver2 >>= assertBool "success"
        almost (el (out2 ! "f") 0) 2e-4 3 (sname s)
        almost (el (out2 ! "x") 0) (sqrt 2) 3 (sname s)
        almost (el (out2 ! "x") 1) 2 3 (sname s)
  , test "Nlp.test_nan" $ do
      x <- SX.sym "x"
      forM_ solvers $ \s -> do
        let solver = solverFor s (nlpSX [("x", x), ("f", -x), ("g", x)])
        forM_ ["x", "g"] $ \w -> do
          let lb = "lb" ++ w
              ub = "ub" ++ w
          forM_ [inp [(lb, 3), (ub, -3)], inp [(lb, dd inf), (ub, dd inf)], inp [(lb, dd (-inf)), (ub, dd (-inf))], inp [(lb, dd (0 / 0))], inp [(ub, dd (0 / 0))]] $ \d ->
            assertThrows "Ill-posed" (call solver d)
  , test "Nlp.test_wrongdims" $ do
      x <- SX.symVec"x" 2
      let x0 = x C.! 0
      forM_ solvers $ \s -> do
        assertThrows "dense vector" (evaluate (solverFor s (nlpSX [("x", x), ("f", -x0), ("g", C.diag x)])))
        assertThrows "dense vector" (evaluate (solverFor s (nlpSX [("x", x), ("f", -x0), ("g", C.mtimes x (C.transpose x))])))
        assertThrows "dense" (evaluate (solverFor s (nlpSX [("x", x), ("f", SX.newWith 1 1), ("g", x)])))
        _ <- evaluate (solverFor s (nlpSX [("x", x), ("f", SX.zerosWith 0 0), ("g", x)]))
        _ <- evaluate (solverFor s (nlpSX [("x", x), ("g", x)]))
        ok
      xd <- SX.symVec"x" 2
      let xv = C.vec (C.diag xd) :: SX
      forM_ solvers $ \s ->
        assertThrows "dense vector" (evaluate (solverFor s (nlpSX [("x", xv), ("f", C.mtimes (C.transpose xv) xv), ("g", xv C.! 0)])))
  , test "Nlp.test_initialcond" $ do
      x <- SX.sym "x"
      forM_ solvers $ \s -> do
        let solver = solverFor s (nlpSX [("x", x), ("f", -cos x), ("g", x)])
        out <- call solver (inp [("x0", col [6 * pi + 0.01]), ("lbx", dd (-inf)), ("ubx", dd inf), ("lbg", -100), ("ubg", 100)])
        success solver >>= assertBool (show s)
        almost (el (out ! "x") 0) (6 * pi) 6 (sname s)
  , test "Nlp.test_boundsviol" $ do
      x <- SX.sym "x"
      forM_ solvers $ \s -> do
        let solver = solverFor s (nlpSX [("x", x), ("f", (x - 1) ** 2), ("g", x)])
        assertThrows "" (call solver (inp [("lbx", col [-10]), ("ubx", col [-20]), ("lbg", col [-10]), ("ubg", col [10])]))
        assertThrows "" (call solver (inp [("lbx", col [-10]), ("ubx", col [10]), ("lbg", col [-10]), ("ubg", col [-20])]))
  , test "Nlp.test_IPOPT" $ do
      x <- SX.sym "x"
      forM_ solvers $ \s -> do
        let solver = solverFor s (nlpSX [("x", x), ("f", (x - 1) ** 2), ("g", x)])
        out <- call solver (inp [("lbx", col [-10]), ("ubx", col [10]), ("lbg", col [-10]), ("ubg", col [10])])
        success solver >>= assertBool "success"
        almost (el (out ! "f") 0) 0 10 (sname s)
        almost (el (out ! "x") 0) 1 9 (sname s)
        notBonmin s $ do
          almost (el (out ! "g") 0) 1 9 (sname s)
          almost (el (out ! "lam_x") 0) 0 8 (sname s)
          almost (el (out ! "lam_g") 0) 0 9 (sname s)
        statStr solver "unified_return_status" >>= assertEqual "status" "SOLVER_RET_SUCCESS"
  , test "Nlp.test_IPOPT_par" $ do
      x <- SX.sym "x"
      p <- SX.sym "p"
      forM_ solvers $ \s -> do
        let solver = solverFor s (nlpSX [("x", x), ("p", p), ("f", (x - p) ** 2), ("g", x)])
        out <- call solver (inp [("lbx", col [-10]), ("ubx", col [10]), ("lbg", col [-10]), ("ubg", col [10]), ("p", 1)])
        success solver >>= assertBool "success"
        almost (el (out ! "f") 0) 0 10 (sname s)
        almost (el (out ! "x") 0) 1 9 (sname s)
        notBonmin s $ do
          almost (el (out ! "lam_x") 0) 0 8 (sname s)
          almost (el (out ! "lam_g") 0) 0 9 (sname s)
  , test "Nlp.test_IPOPTinf" $ do
      x <- SX.sym "x"
      forM_ solvers $ \s -> do
        let nlp = nlpSX [("x", x), ("f", (x - 1) ** 2), ("g", x)]
        forM_ [inp [("lbx", col [-inf]), ("ubx", col [inf]), ("lbg", col [-inf]), ("ubg", col [inf])], inp []] $ \i -> do
          let solver = solverFor s nlp
          out <- call solver i
          success solver >>= assertBool "success"
          almost (el (out ! "f") 0) 0 10 (sname s)
          almost (el (out ! "x") 0) 1 7 (sname s)
          notBonmin s $ do
            almost (el (out ! "lam_x") 0) 0 9 (sname s)
            almost (el (out ! "lam_g") 0) 0 9 (sname s)
  , test "Nlp.test_IPOPTrb" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      forM_ solvers $ \s -> unless (sname s == "sqpmethod" && sin_ "regularize" s) $ do
        let solver = solverFor s (nlpSX [("x", C.vcat [x, y]), ("f", rosen 1 x y)])
        out <- call solver (inp [("lbx", rep (-10) 2), ("ubx", rep 10 2)])
        success solver >>= assertBool "success"
        almost (el (out ! "f") 0) 0 10 (sname s)
        almost (el (out ! "x") 0) 1 6 (sname s)
        almost (el (out ! "x") 1) 1 6 (sname s)
        notBonmin s $ do
          almost (el (out ! "lam_x") 0) 0 5 (sname s)
          almost (el (out ! "lam_x") 1) 0 5 (sname s)
  , test "Nlp.test_IPOPTrb2" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      forM_ solvers $ \s -> unless (sname s == "sqpmethod" && sin_ "regularize" s) $ do
        let solver = solverFor s (nlpSX [("x", C.vcat [x, y]), ("f", rosen 1 x y), ("g", x + y)])
        out <- call solver (inp [("lbx", rep (-10) 2), ("ubx", rep 10 2), ("lbg", col [-10]), ("ubg", col [10])])
        success solver >>= assertBool "success"
        almost (el (out ! "f") 0) 0 6 (sname s)
        almost (el (out ! "x") 0) 1 6 (sname s)
        almost (el (out ! "x") 1) 1 6 (sname s)
        notBonmin s $ do
          almost (el (out ! "lam_x") 0) 0 5 (sname s)
          almost (el (out ! "lam_x") 1) 0 5 (sname s)
          almost (el (out ! "lam_g") 0) 0 5 (sname s)
  , test "Nlp.test_IPOPTrbf" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      forM_ solvers $ \s -> do
        let solver = solverFor s (nlpSX [("x", C.vcat [x, y]), ("f", rosen 1 x y), ("g", x + y)])
            x0 = if sin_ "qrqp" s then col [0.6, 1] else col [0, 1]
        out <- call solver (inp [("x0", x0), ("lbx", col [-10, 1]), ("ubx", col [10, 1]), ("lbg", col [-10]), ("ubg", col [10])])
        success solver >>= assertBool "success"
        almost (el (out ! "f") 0) 0 10 (sname s)
        almost (el (out ! "x") 0) 1 7 (sname s)
        almost (el (out ! "x") 1) 1 7 (sname s)
        notBonmin s $ do
          almost (el (out ! "lam_x") 0) 0 5 (sname s)
          almost (el (out ! "lam_x") 1) 0 5 (sname s)
          almost (el (out ! "lam_g") 0) 0 5 (sname s)
  , test "Nlp.test_ipopt_linear_solvers" $ do
      requireNlpsol "ipopt"
      x <- SX.sym "x"
      y <- SX.sym "y"
      let lsolvers = "mumps" : ["spral" | "spral" `isInfixOf` CasadiMeta.featureList]
          nlp = nlpSX [("x", C.vcat [x, y]), ("f", rosen 1 x y), ("g", x ** 2 + y ** 2)]
      forM_ lsolvers $ \ls -> do
        out <- call (C.nlpsolWith "mysolver" "ipopt" nlp (dict [("ipopt.linear_solver", v ls)]))
                 (inp [("x0", col [0.5, 0.5]), ("lbx", rep (-10) 2), ("ubx", rep 10 2), ("lbg", col [0]), ("ubg", col [1])])
        almost (el (out ! "f") 0) cR 7 ls
        almost (el (out ! "x") 0) (xR !! 0) 7 ls
        almost (el (out ! "x") 1) (xR !! 1) 7 ls
  , test "Nlp.test_ipopt_stats_per_call" $ do
      requireNlpsol "ipopt"
      x <- MX.sym "x"
      let solver = C.nlpsol "solver" "ipopt" (nlpMX [("x", x), ("f", x ** 2)])
      _ <- call solver (inp [])
      s1 <- stat solver "n_call_nlp_f"
      _ <- call solver (inp [])
      s2 <- stat solver "n_call_nlp_f"
      assertEqual "n_call_nlp_f" s1 s2
  , test "Nlp.test_warmstart" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      let nlp = nlpSX [("x", C.vcat [x, y]), ("f", rosen 1 x y), ("g", x ** 2 + y ** 2)]
          i = inp [("x0", col [0.5, 0.5]), ("lbx", rep (-10) 2), ("ubx", rep 10 2), ("lbg", col [0]), ("ubg", col [1])]
      forM_ solvers $ \s -> do
        out <- call (solverFor s nlp) i
        rhb2Checks s out
        when ("ipopt" `isInfixOf` sname s) $ do
          let o = with s [("ipopt.warm_start_init_point", v "yes"), ("ipopt.warm_start_bound_push", dbl 1e-6),
                          ("ipopt.warm_start_slack_bound_push", dbl 1e-6), ("ipopt.warm_start_mult_bound_push", dbl 1e-6), ("ipopt.mu_init", dbl 1e-6)]
              i2 = Map.union (inp [("x0", out ! "x"), ("lam_g0", out ! "lam_g"), ("lam_x0", out ! "lam_x")]) i
          _ <- call (C.nlpsolWith "mysolver" (sname s) nlp o) i2
          ok
  , test "Nlp.test_IPOPTrhb2_gen" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      let nlp = nlpSX [("x", C.vcat [x, y]), ("f", rosen 1 x y), ("g", x ** 2 + y ** 2)]
          i = inp [("x0", col [0.5, 0.5]), ("lbx", rep (-10) 2), ("ubx", rep 10 2), ("lbg", col [0]), ("ubg", col [1])]
      forM_ solvers $ \s -> do
        let solver = solverFor s nlp
        out <- call solver i
        rhb2Checks s out
        checkSerialize solver i
  , test "Nlp.test_jacG_empty" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      forM_ solvers $ \s -> unless (sname s == "sqpmethod") $ do
        let solver = solverFor s (nlpSX [("x", C.vcat [x, y]), ("f", rosen 1 x y), ("g", 1)])
        out <- call solver (inp [("x0", col [0.5, 0.5]), ("lbx", rep (-10) 2), ("ubx", rep 10 2), ("lbg", col [0]), ("ubg", col [2])])
        chk (out ! "f") (col [0]) 5 (sname s)
        chk (out ! "x") (col [1, 1]) 5 (sname s)
        notBonmin s $ do
          chk (out ! "lam_x") (col [0, 0]) 5 (sname s)
          chk (out ! "lam_g") (col [0]) 5 (sname s)
  , test "Nlp.test_IPOPTrhb2_gen_par" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      p <- SX.sym "p"
      forM_ solvers $ \s -> do
        let solver = solverFor s (nlpSX [("x", C.vcat [x, y]), ("p", p), ("f", rosen p x y), ("g", x ** 2 + y ** 2)])
        out <- call solver (inp [("x0", col [0.5, 0.5]), ("lbx", rep (-10) 2), ("ubx", rep 10 2), ("lbg", col [0]), ("ubg", col [1]), ("p", col [1])])
        rhb2Checks s out
  , test "Nlp.test_IPOPTrhb_gen" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      forM_ solvers $ \s -> unless (sname s == "sqpmethod" && sin_ "regularize" s) $ do
        out <- call (solverFor s (nlpSX [("x", C.vcat [x, y]), ("f", rosen 1 x y)])) (inp [("lbx", rep (-10) 2), ("ubx", rep 10 2)])
        let xdig = if sname s == "uno" && sin_ "LBFGS" s then 7 else 6
        almost (el (out ! "f") 0) 0 10 (sname s)
        almost (el (out ! "x") 0) 1 xdig (sname s)
        almost (el (out ! "x") 1) 1 xdig (sname s)
        notBonmin s $ do
          almost (el (out ! "lam_x") 0) 0 8 (sname s)
          almost (el (out ! "lam_x") 1) 0 8 (sname s)
  , test "Nlp.test_IPOPTrhb_gen_xnonfree" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      forM_ solvers $ \s -> unless (sname s == "sqpmethod" && sin_ "regularize" s) $ do
        out <- call (solverFor s (nlpSX [("x", C.vcat [x, y]), ("f", rosen 1 x y)])) (inp [("lbx", col [1, -10]), ("ubx", col [1, 10])])
        almost (el (out ! "f") 0) 0 10 (sname s)
        almost (el (out ! "x") 0) 1 9 (sname s)
        almost (el (out ! "x") 1) 1 6 (sname s)
        notBonmin s $ do
          almost (el (out ! "lam_x") 0) 0 6 (sname s)
          almost (el (out ! "lam_x") 1) 0 6 (sname s)
  , test "Nlp.test_IPOPTrhb_gen_par" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      p <- SX.sym "p"
      forM_ solvers $ \s -> unless (sname s == "sqpmethod" && sin_ "regularize" s) $ do
        out <- call (solverFor s (nlpSX [("x", C.vcat [x, y]), ("p", p), ("f", rosen p x y)])) (inp [("lbx", rep (-10) 2), ("ubx", rep 10 2), ("p", 1)])
        let xdig = if sname s == "uno" && sin_ "LBFGS" s then 7 else 6
        almost (el (out ! "f") 0) 0 10 (sname s)
        almost (el (out ! "x") 0) 1 xdig (sname s)
        almost (el (out ! "x") 1) 1 xdig (sname s)
  , test "Nlp.test_IPOPTnorm" $ do
      let n = 10
      x <- MX.symVec"x" n
      let x0 = C.linspace (dd 0) (dd 1) n :: DM
          d = x - MX.new x0
          nlp = nlpMX [("x", x), ("f", C.dot d d), ("g", 2 * x)]
      forM_ solvers $ \s -> do
        out <- call (solverForMX s nlp) (inp [("lbx", rep (-10) n), ("ubx", rep 10 n), ("lbg", rep (-10) n), ("ubg", rep 10 n)])
        almost (el (out ! "f") 0) 0 10 (sname s)
        chk (out ! "x") x0 8 (sname s)
        notBonmin s $ do
          chk (out ! "lam_x") (DM.zerosWith 10 1) 8 (sname s)
          almost (el (out ! "lam_g") 1) 0 8 (sname s)
  , test "Nlp.test_IPOPTnoc" $ do
      x <- SX.sym "x"
      forM_ solvers $ \s -> do
        out <- call (solverFor s (nlpSX [("x", x), ("f", (x - 1) ** 2)])) (inp [("lbx", col [-10]), ("ubx", col [10])])
        almost (el (out ! "f") 0) 0 10 (sname s)
        almost (el (out ! "x") 0) 1 7 (sname s)
  , test "Nlp.test_IPOPTmx" $ do
      x <- MX.sym "x"
      forM_ solvers $ \s -> do
        out <- call (solverForMX s (nlpMX [("x", x), ("f", (x - 1) ** 2), ("g", 2 * x)])) (inp [("lbx", col [-10]), ("ubx", col [10]), ("lbg", col [-10]), ("ubg", col [10])])
        almost (el (out ! "f") 0) 0 10 (sname s)
        almost (el (out ! "x") 0) 1 9 (sname s)
  , test "Nlp.test_IPOPTc" $ overconstrained (\x -> [x, x, x]) 9 5
  , test "Nlp.test_IPOPTc2" $ overconstrained (\x -> [x, x, x + x]) 10 8
  , test "Nlp.test_IPOPTcmx" $ do
      x <- MX.sym "x"
      forM_ solvers $ \s -> do
        out <- call (solverForMX s (nlpMX [("x", x), ("f", (x - 1) ** 2), ("g", C.vcat [2 * x, 3 * x, 4 * x])]))
                 (inp [("lbx", col [-10]), ("ubx", col [10]), ("lbg", col [-10, -10, -10]), ("ubg", col [10, 10, 10])])
        almost (el (out ! "f") 0) 0 9 (sname s)
        almost (el (out ! "x") 0) 1 8 (sname s)
  , test "Nlp.test_IPOPTdeg" $ degenerate (\x y -> [x - y, x]) (col [0, 3]) (col [0, 3])
  , test "Nlp.test_IPOPTdegc" $ degenerate (\x y -> [x - y, x, x + y]) (col [0, 3, -10]) (col [0, 3, 10])
  , test "Nlp.test_XfreeChange" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      forM_ solvers $ \s -> do
        let solver = solverFor s (nlpSX [("x", C.vcat [x, y]), ("f", rosen 1 x y), ("g", x + y)])
            x0 = if sin_ "qrqp" s then col [0.6, 1] else col [0, 1]
        _ <- call solver (inp [("x0", x0), ("lbx", col [-10, -10]), ("ubx", col [10, 10]), ("lbg", col [-10]), ("ubg", col [10])])
        out <- call solver (inp [("x0", x0), ("lbx", col [-10, 1]), ("ubx", col [10, 1]), ("lbg", col [-10]), ("ubg", col [10])])
        almost (el (out ! "f") 0) 0 9 (sname s)
        almost (el (out ! "x") 0) 1 6 (sname s)
        almost (el (out ! "x") 1) 1 6 (sname s)
  , test "Nlp.test_activeLBX" $ active (col [-10, 1.2]) (col [10, 2]) (col [-10]) (col [10]) (\s -> if sin_ "qrqp" s then col [0.5, 1] else col [0, 1]) $ \s out ->
      if el (out ! "x") 0 < 0
        then do
          almost (el (out ! "f") 0) 4.3817250416084308 6 (sname s)
          almost (el (out ! "x") 0) (-1.0910624688699295) 6 (sname s)
          almost (el (out ! "x") 1) 1.2 5 (sname s)
          notBonmin s $ almost (el (out ! "lam_x") 1) (-1.9165378046901287) 4 (sname s)
        else do
          almost (el (out ! "f") 0) 9.0908263002590e-3 6 (sname s)
          almost (el (out ! "x") 0) 1.0952466252248 6 (sname s)
          almost (el (out ! "x") 1) 1.2 5 (sname s)
          notBonmin s $ do
            almost (el (out ! "lam_x") 0) 0 8 (sname s)
            almost (el (out ! "lam_x") 1) (-8.6963632695079e-2) 4 (sname s)
            almost (el (out ! "lam_g") 0) 0 8 (sname s)
  , test "Nlp.test_activeLBG" $ active (col [-10, -10]) (col [10, 10]) (col [2.2]) (col [10]) (\s -> if sin_ "qrqp" s then col [1.5, 1] else col [0, 1]) $ \s out -> do
      almost (el (out ! "f") 0) 4.252906468284e-3 6 (sname s)
      almost (el (out ! "x") 0) 1.065181061847138 6 (sname s)
      almost (el (out ! "x") 1) 1.1348189166291160 6 (sname s)
      notBonmin s $ do
        almost (el (out ! "lam_x") 0) 0 8 (sname s)
        almost (el (out ! "lam_x") 1) 0 4 (sname s)
        almost (el (out ! "lam_g") 0) (-4.1644422845712e-2) 3 (sname s)
  , test "Nlp.test_activeUBG" $ active (col [-10, -10]) (col [10, 10]) (col [0]) (col [1.8]) (\s -> if sin_ "qrqp" s then col [1.5, 1] else col [0, 1]) $ \s out -> do
      almost (el (out ! "f") 0) 4.64801220074552e-3 6 (sname s)
      almost (el (out ! "x") 0) 9.318651964592811e-1 5 (sname s)
      almost (el (out ! "x") 1) 8.68134821123689e-1 5 (sname s)
      notBonmin s $ do
        almost (el (out ! "lam_x") 0) 0 8 (sname s)
        almost (el (out ! "lam_x") 1) 0 4 (sname s)
        almost (el (out ! "lam_g") 0) 4.75846495145007e-2 5 (sname s)
  , test "Nlp.test_activeUBX" $ active (col [-10, 0]) (col [10, 0.9]) (col [-10]) (col [10]) (const (col [0, 1])) $ \s out -> do
      almost (el (out ! "f") 0) 2.626109721583e-3 6 (sname s)
      almost (el (out ! "x") 0) 9.4882542279172277e-01 6 (sname s)
      almost (el (out ! "x") 1) 0.9 6 (sname s)
      notBonmin s $ do
        almost (el (out ! "lam_x") 0) 0 8 (sname s)
        almost (el (out ! "lam_x") 1) 5.39346608659e-2 4 (sname s)
        almost (el (out ! "lam_g") 0) 0 8 (sname s)
  , test "Nlp.test_QP" $ do
      let n = 50
      x <- SX.symVec"x" n
      let x0 = col [fromIntegral i | i <- [0 .. n - 1]]
          h = C.diag (col [fromIntegral i | i <- [1 .. n]]) :: DM
          e = x - SX.new x0
          obj = 0.5 * C.mtimesList [C.transpose e, SX.new h, e] :: SX
      forM_ solvers $ \s -> unless (sname s == "sqpmethod" && sin_ "limited-memory" s) $ do
        out <- call (solverFor s (nlpSX [("x", x), ("f", obj)])) (inp [("lbx", -1000), ("ubx", 1000)])
        chk (out ! "x") x0 2 (sname s)
        almost (el (out ! "f") 0) 0 3 (sname s)
        notBonmin s $ chk (out ! "lam_x") (DM.zerosWith n 1) 4 (sname s)
  , test "Nlp.test_QP2" $ qp2 (DM.new [[1, -1], [-1, 2]]) (col [0.5, 0]) (col [0.5, inf]) $ \s _ out -> do
      almost (el (out ! "x") 0) 0.5 6 (sname s)
      almost (el (out ! "x") 1) 1.25 6 (sname s)
      notBonmin s $ do
        almost (el (out ! "lam_x") 0) 4.75 6 (sname s)
        almost (el (out ! "lam_x") 1) 0 6 (sname s)
        chk (out ! "lam_g") (col [0, 2, 0]) 6 (sname s)
      almost (el (out ! "f") 0) (-7.4375) 6 (sname s)
  , test "Nlp.test_QP2_unconvex" $ qp2 (DM.new [[1, -1], [-1, -2]]) (col [0, 0]) (col [inf, inf]) $ \s msg out -> do
      almost (el (out ! "x") 0) (2 / 3) 6 msg
      almost (el (out ! "x") 1) (4 / 3) 6 msg
      notBonmin s $ do
        almost (el (out ! "lam_x") 0) 0 6 msg
        almost (el (out ! "lam_x") 1) 0 6 msg
        chk (out ! "lam_g") (col [4 + 8 / 9, 20 / 9, 0]) 6 msg
      almost (el (out ! "f") 0) (-10 - 16 / 9) 6 msg
  , test "Nlp.test_bug" $ do
      x <- MX.symVec"x" 3
      y <- MX.symVec"y" 2
      aa <- MX.symVec"aa" 5
      let f = Function.new "f" [x, y] [MX.new (1 :: Double)]
          fcall = C.apply1 f [aa C.! C.range 0 3, aa C.! C.range 3 5]
      forM_ solvers $ \s -> evaluate (solverForMX s (nlpMX [("x", aa), ("f", fcall)])) >> ok
  , test "Nlp.test_missing_symbols" $ do
      x <- MX.sym "x"
      p <- MX.sym "p"
      forM_ solvers $ \s -> assertThrows "[p] are free" (evaluate (C.nlpsolWith "solver" (sname s) (nlpMX [("x", x), ("f", (x - p) ** 2)]) (sopts s)))
  , test "Nlp.test_no_success" $ do
      requireNlpsol "ipopt"
      x <- SX.sym "x"
      y <- SX.sym "y"
      let nlp = nlpSX [("x", C.vcat [x, y]), ("f", rosen 1 x y), ("g", C.vcat [x + 1, x - 2])]
          i = inp [("x0", 0), ("lbg", 0), ("ubg", 0)]
          solver = C.nlpsol "solver" "ipopt" nlp
      _ <- call solver i
      success solver >>= assertBool "no success" . not
      assertThrows "process" (call (C.nlpsolWith "solver" "ipopt" nlp (dict [("error_on_fail", v True)])) i)
  , test "Nlp.test_postpone_expand" $ do
      requireNlpsol "ipopt"
      x <- MX.sym "x"
      let jac = Function.named "jac_f" [x, MX.newWith 1 1] [-x] ["x", "out_r"] ["jac_r_x"]
          f = Function.namedWith "f" [x] [x ** 2] ["x"] ["r"] (dict [("custom_jacobian", v jac), ("jac_penalty", int 0)])
          nlp = nlpMX [("x", x), ("f", C.apply1 f [x - 3])]
          cases = [ ([("ipopt.max_iter", int 5)], Right "SOLVER_RET_LIMITED", "MXFunction")
                  , ([("ipopt.max_iter", int 5), ("expand", v True)], Left "Solve_Succeeded", "SXFunction")
                  , ([("ipopt.max_iter", int 5), ("postpone_expand", v True)], Right "SOLVER_RET_LIMITED", "MXFunction")
                  , ([("ipopt.max_iter", int 5), ("expand", v True), ("postpone_expand", v True)], Right "SOLVER_RET_LIMITED", "SXFunction") ]
      forM_ cases $ \(o, st, cls) -> do
        let solver = C.nlpsolWith "solver" "ipopt" nlp (dict o)
        _ <- call solver (inp [])
        case st of
          Right u -> statStr solver "unified_return_status" >>= assertEqual "unified_return_status" u
          Left r -> statStr solver "return_status" >>= assertEqual "return_status" r
        assertBool cls (Function.isA (Function.getFunctionWith solver "nlp_jac_g") cls)
  , test "Nlp.test_iteration_Callback" $ do
      requireNlpsol "ipopt"
      x <- SX.sym "x"
      y <- SX.sym "y"
      let nlp = nlpSX [("x", C.vcat [x, y]), ("f", rosen 1 x y), ("g", x + y)]
          mk wrong = do
            calls <- newIORef (0 :: Int)
            cb <- Impl.fromImpl Impl.defImpl
              { Impl.getNIn = Just (return C.nlpsolNOut)
              , Impl.getNOut = Just (return 1)
              , Impl.getSparsityIn = Just $ \i -> return $ case C.nlpsolOutAt i of
                  "f" -> Sparsity.scalar
                  n | n `elem` ["x", "lam_x"] -> Sparsity.dense 2
                    | n `elem` ["g", "lam_g"] -> Sparsity.dense (if wrong then 2 else 1)
                  _ -> Sparsity.new 0 0
              , Impl.eval = Just (\_ -> modifyIORef calls (+ 1) >> return [dd 0])
              }
            Callback.construct cb "mycallback"
            return (cb, calls)
      (cb, calls) <- mk False
      let solver = C.nlpsolWith "solver" "ipopt" nlp (dict [("iteration_callback", v (Callback.asFunction cb)), ("ipopt.tol", dbl 1e-8), ("ipopt.max_iter", int 50)])
      _ <- call solver (inp [("lbx", -10), ("ubx", 10), ("lbg", -10), ("ubg", 10)])
      n <- iterCount solver
      readIORef calls >>= assertEqual "callback calls" (n + 1)
      (cb2, _) <- mk True
      assertThrows "Callback function input size mismatch"
        (evaluate (C.nlpsolWith "solver" "ipopt" nlp (dict [("iteration_callback", v (Callback.asFunction cb2)), ("ipopt.tol", dbl 1e-8), ("ipopt.max_iter", int 50)])))
  , test "Nlp.test_pathological" $ pathological (\x y -> [("f", (1 - x) ** 2 + y ** 2)]) [("x0", col [1, 1]), ("lbx", col [-10, -1]), ("ubx", col [10, 2])] (col [1, 0]) (Just (col [0, 0]))
  , test "Nlp.test_pathological2" $ pathological (\x y -> [("f", (1 - x) ** 2 + y)]) [("x0", col [1, 1]), ("lbx", col [-10, 0]), ("ubx", col [10, 2])] (col [1, 0]) (Just (col [0, -1]))
  , test "Nlp.test_pathological3" $ pathological (\x y -> [("f", (1 - x) ** 2), ("g", x + y)])
      [("x0", col [1, 1]), ("lbx", col [-10, 0]), ("ubx", col [10, 2]), ("lbg", col [2]), ("ubg", col [2])] (col [1, 1]) (Just (col [0, 0]))
  , test "Nlp.test_pathological4" $ do
      x <- SX.sym "x"
      forM_ solvers $ \s -> do
        out <- call (solverFor s (nlpSX [("x", x), ("f", x * x)])) (inp [("x0", col [0]), ("lbx", col [0]), ("ubx", col [0])])
        chk (out ! "f") (col [0]) 7 (sname s)
        chk (out ! "x") (col [0]) 7 (sname s)
        notBonmin s $ chk (out ! "lam_x") (col [0]) 7 (sname s)
  , test "Nlp.test_nlp_sensitivity" $ do
      x <- MX.sym "x"
      p <- MX.sym "p"
      let nlp = nlpMX [("x", x), ("p", p), ("f", (sin x - p ** 2) ** 2), ("g", x)]
      forM_ solvers $ \s -> unless (sin_ "ipopt" s) $ do
        let solver = solverForMX s nlp
        _ <- call solver (inp [("lbg", 0), ("x0", 0), ("p", 0.5)])
        let z = Function.callSymbolic solver (nlpMX [("p", p), ("x0", x), ("lbg", 0)]) ! "x"
            z2 = asin (p ** 2)
            f = Function.new "f" [x, p] [z, C.jacobian z p]
            f2 = Function.new "f" [x, p] [z2, C.jacobian z2 p]
        checkLight f f2 [dd 0, dd 0.5] 6 (show s)
  , test "Nlp.test_nlp_sensitivity_equality_zero_multiplier" $ do
      requireConic "qrqp"
      x <- MX.symVec"x" 3
      p <- MX.sym "p"
      let nlp = nlpMX [("x", x), ("p", p), ("f", (x C.! 0 - p) ** 2), ("g", x C.! 1 - x C.! 0)]
          solver = C.nlpsolWith "solver" "sqpmethod" nlp (dict [("qpsol", v "qrqp"), ("qpsol_options", v (dict [("print_iter", v False), ("print_header", v False)])),
                     ("print_iteration", v False), ("print_header", v False), ("print_status", v False), ("sens_force_equality", v True)])
          r = Function.callSymbolic solver (nlpMX [("p", p), ("lbg", 0), ("ubg", 0), ("lbx", C.vcat [MX.new (-inf), MX.new (-inf), p]), ("ubx", C.vcat [MX.new inf, MX.new inf, p])])
          lam = C.apply1 (Function.new "lam" [p] [C.vcat [r ! "lam_g", r ! "lam_x"]]) [dd 0]
      assertEqual "norm_inf" 0 (DM.toDouble (C.normInf lam))
      let z = r ! "x"
          z2 = C.vcat [p, p, p]
      checkLight (Function.new "f" [p] [z, C.jacobian z p]) (Function.new "f" [p] [z2, C.jacobian z2 p]) [dd 0] 8 ""
  , test "Nlp.test_regularize_sqpmethod" $ do
      requireConic "qrqp"
      x <- MX.symVec"x" 2
      let mk :: [[Double]] -> [(String, Value)] -> Function.Function
          mk hm opts = C.nlpsolWith "mysolver" "sqpmethod" (nlpMX [("x", x), ("f", 0.5 * C.bilinWith (MX.new (DM.new hm)) x x), ("g", x C.! 1)])
                         (dict ([("qpsol", v "qrqp"), ("qpsol_options", v (dict [("print_problem", v True)]))] ++ opts))
          cases = [ ([[1, 0], [0, -2]], [], 1, "H:\n[[1, 0], \n [0, -2]]")
                  , ([[1, 0], [0, -2]], [("convexify_strategy", v "regularize"), ("convexify_margin", int 0)], 2, "H:\n[[3, 0], \n [0, 0]]")
                  , ([[1, 0], [0, -2]], [("convexify_strategy", v "regularize"), ("convexify_margin", dbl 1e-4)], 2, "H:\n[[3.0001, 0], \n [0, 0.0001]]")
                  , ([[1, 0], [0, 2]], [], 1, "H:\n[[1, 0], \n [0, 2]]")
                  , ([[1, 0], [0, 2]], [("convexify_strategy", v "regularize")], 1, "H:\n[[1, 0], \n [0, 2]]") ]
      forM_ cases $ \(hm, o, iters, hText) -> do
        let solver = mk hm o
        (r, out) <- captureFd stdOutput (call solver (inp [("lbg", 2), ("ubg", 2)]))
        res <- either throwIO return r
        assertBool ("expected " ++ show hText ++ " in:\n" ++ out) (hText `isInfixOf` out)
        iterCount solver >>= assertEqual "iter_count" iters
        chk (res ! "x") (col [0, 2]) 6 ""
  , test "Nlp.test_indefinite" $ do
      x <- MX.symVec"x" 2
      let nlp = nlpMX [("x", x), ("f", 0.5 * C.bilinWith (MX.new (DM.new [[1, 0], [0, -2 :: Double]])) x x), ("g", x C.! 1)]
      forM_ solvers $ \s -> do
        o <- call (solverForMX s nlp) (inp [("lbg", 2), ("ubg", 2)])
        chk (o ! "x") (col [0, 2]) 6 (show s)
        notBonmin s $ chk (o ! "lam_g") (col [4]) 6 (show s)
  , test "Nlp.test_gauss_newton_sqpmethod" $ gaussNewton "sqpmethod" "Hessian must be symmetric" True
      [("convexify_strategy", v "regularize"), ("qpsol", v "qrqp")]
  , test "Nlp.test_gauss_newton_ipopt" $ gaussNewton "ipopt" "Hessian must be upper triangular" False []
  , test "Nlp.test_simple_bounds_sign_issue" $ do
      requireNlpsol "ipopt"
      let bs = [(-2, 3), (2, 2), (-2, 3), (2, 2), (-2, 3), (-2, 3), (-2, 3)]
          cs = [1, 1, 0.3, 0.7, -1, -0.7, 0.3]
      xs <- SX.sym "x"
      forM_ [xs, -xs] $ \f -> forM_ (zip bs cs) $ \((lb, ub), c) -> do
        let nlp = nlpSX [("x", xs), ("f", f), ("g", SX.new c * xs)]
        signCase (C.nlpsol "solver" "ipopt" nlp) (C.nlpsolWith "solver" "ipopt" nlp (dict [("detect_simple_bounds", v True)])) lb ub
      xm <- MX.sym "x"
      forM_ [xm, -xm] $ \f -> forM_ (zip bs cs) $ \((lb, ub), c) -> do
        let nlp = nlpMX [("x", xm), ("f", f), ("g", MX.new c * xm)]
        signCase (C.nlpsol "solver" "ipopt" nlp) (C.nlpsolWith "solver" "ipopt" nlp (dict [("detect_simple_bounds", v True)])) lb ub
  , test "Nlp.test_simple_bounds_equality" $ do
      requireNlpsol "ipopt"
      x <- MX.sym "x"
      y <- MX.sym "y"
      let nlp = nlpMX [("x", C.vcat [x, y]), ("f", x), ("g", C.vcat [x ** 2 + y ** 2, x, x * y])]
          eqs = ("equality", v [True, False, False])
          solverRef = C.nlpsolWith "solver" "ipopt" nlp (dict [eqs])
          solver = C.nlpsolWith "solver" "ipopt" nlp (dict [("detect_simple_bounds", v True), eqs])
      checkLight solver solverRef (positional solver (inp [("x0", col [0.2, 0.6]), ("lbg", col [1, -2, -5]), ("ubg", col [1, 2, 5])])) 9 ""
  , test "Nlp.test_issue_3407" $ do
      requireNlpsol "ipopt"
      opti <- Opti.new
      x <- Opti.variable opti
      Opti.minimize opti (x ** 2)
      let f = Function.newWith "f" [x] [3 * x, MX.attachAssert x (x .> 1) ** 2] (dict [("never_inline", v True)])
          [y, z] = C.apply f [x]
      Opti.subjectTo opti (y .<= 10)
      Opti.subjectTo opti (z .== 3)
      Opti.setInitial opti x 3
      Opti.solverWith opti "ipopt" (dict [("detect_simple_bounds", v True)]) Map.empty
      _ <- Opti.solve opti
      ok
  , test "Nlp.test_issue_4235" $ do
      requireNlpsol "ipopt"
      forM_ [False, True] $ \expand -> do
        opti <- Opti.new
        x <- Opti.variable opti
        Opti.minimize opti (x ** 2)
        let f = Function.new "f" [x] [3 * x, MX.attachAssert x (x .> 1000) ** 2]
            [y, z] = C.apply f [2 * x]
        Opti.subjectTo opti (y .<= 10)
        Opti.subjectTo opti (z .== 3)
        Opti.setInitial opti x 3
        if not expand
          then do
            Opti.solverWith opti "ipopt" (dict [("detect_simple_bounds", v True)]) Map.empty
            assertThrows "" (Opti.solve opti)
          else do
            -- Expand removes the assertion
            Opti.solverWith opti "ipopt" (dict [("expand", v True), ("detect_simple_bounds", v True)]) Map.empty
            _ <- Opti.solve opti
            ok
  , test "Nlp.test_derivative" $ do
      g <- newRng 1
      forM_ [True, False] $ \withG -> do
        x <- MX.symVec"x" 3
        p <- MX.symVec"p" 3
        let nlp = nlpMX ([("x", x), ("p", p), ("f", C.sumsqr (sin x - p))] ++ [("g", x) | withG])
            solver = C.nlpsolWith "solver" "sqpmethod" nlp (dict [("qpsol", v "qrqp")])
            args = nlpMX ([("p", p), ("x0", 0)] ++ (if withG then [("lbg", MX.new (-inf)), ("ubg", MX.new inf)] else []))
            res = Function.callSymbolic solver args
        checkFunction g (Function.new "f" [p] [res ! "x"]) (Function.new "f_ref" [p] [asin p]) [col [0.1, 0.2, 0.3]]
  , test "Nlp.test_exception_in_oraclefunction" $ do
      x <- MX.sym "x"
      let nlp = nlpMX [("x", x), ("f", (x - 1) ** 2), ("g", MX.attachAssertWith x (C.ne x x) "Cuckoo")]
      forM_ solvers $ \s -> do
        assertInAnyOutput "Cuckoo" (call (solverForMX s nlp) (inp [("lbx", col [-10]), ("ubx", col [10]), ("lbg", col [-10]), ("ubg", col [10])]))
  , test "Nlp.test_unsolved_stats" $ do
      x <- MX.sym "x"
      let nlp = nlpMX [("x", x), ("f", (x - 1) ** 2), ("g", MX.attachAssertWith x (C.ne x x) "Cuckoo")]
      forM_ solvers $ \s -> assertThrows "No stats available" (Function.stats (solverForMX s nlp))
  , test "Nlp.test_nlp_signature" $ do
      x <- MX.sym "x"
      assertThrows "must have inputs (x, p) and outputs (f, g)" (evaluate (C.nlpsol "solver" "ipopt" (Function.named "nlp" [x] [x ** 2] ["a"] ["b"])))
  , test "Nlp.test_thread_map_reuses_solver_memory" $ do
      let cases = [("ipopt", dict []), ("ipopt", dict [("ipopt.print_level", int 0), ("ipopt.sb", v "yes"), ("print_time", v False)]), ("bonmin", dict [])]
      forM_ cases $ \(plugin, o) -> when (C.hasNlpsol plugin) $ do
        x <- MX.symVec"x" 2
        p <- MX.sym "p"
        pp <- MX.sym "P"
        let solver = C.nlpsolWith "solver" plugin (nlpMX [("x", x), ("p", p), ("f", C.sumsqr (x - p))]) o
            par = Function.new "par" [pp] [(Function.callSymbolic solver (nlpMX [("x0", 0), ("p", pp)]) ! "x") C.! 0]
            m = Function.mapThreads par 8 "thread" 4
            ps = row [fromIntegral k | k <- [0 .. 7 :: Int]]
        forM_ [1 .. 5 :: Int] $ \_ -> do
          r <- C.orThrow (Function.call m [ps])
          chk (head r) ps 6 plugin
  , test "Nlp.test_ipopt_custom_jac" $ do
      requireNlpsol "ipopt"
      x <- SX.sym "x"
      y <- SX.sym "y"
      w <- SX.sym "w"
      let p = SX.newWith 0 1
          g = y - x ** 2 - w
          xx = C.vcat [x, y, w]
          nlp = nlpSX [("x", xx), ("f", (1 - x) ** 2 + 100 * w ** 2), ("g", g)]
          refSolver = C.nlpsol "solver" "ipopt" nlp
          jacG = Function.named "nlp_jac_g" [xx, p] [g, C.jacobian g xx] ["x", "p"] ["g", "jac_g_x"]
          solver = C.nlpsolWith "solver" "ipopt" nlp (dict [("cache", v (dict [("nlp_jac_g", v jacG)]))])
      _ <- call refSolver (inp [("x0", 0), ("lbg", 0), ("ubg", 0)])
      _ <- call solver (inp [("x0", 0), ("lbg", 0), ("ubg", 0)])
      success solver >>= assertBool "success"
      checkLight (Function.getFunctionWith refSolver "nlp_jac_g") (Function.getFunctionWith solver "nlp_jac_g") [col [0.11, 0.3, 0.7], dd 0] 9 ""
  -- test_ccopt, test_alpaqa, test_conopt_*, test_knitro_options_file, test_uno_linear_solvers: plugins left out of the table
  -- test_infeasible, test_cvx_sqpmethod: codegen (check_codegen with gcc) or numpy eigh; not ported
  -- test_simple_bounds_detect*, test_ipopt_detect_simple_bounds, test_ipopt_custom_hess, test_option_propagation: not ported
  ]

active :: DM -> DM -> DM -> DM -> (S -> DM) -> (S -> Map.Map String DM -> IO ()) -> IO ()
active lbx ubx lbg ubg x0 checks = do
  x <- SX.sym "x"
  y <- SX.sym "y"
  forM_ solvers $ \s -> do
    out <- call (solverFor s (nlpSX [("x", C.vcat [x, y]), ("f", rosen 1 x y), ("g", x + y)]))
             (inp [("x0", x0 s), ("lbx", lbx), ("ubx", ubx), ("lbg", lbg), ("ubg", ubg)])
    checks s out

qp2 :: DM -> DM -> DM -> (S -> String -> Map.Map String DM -> IO ()) -> IO ()
qp2 h lbx ubx checks = do
  x <- SX.symVec"x" 2
  let g = col [-2, -6]
      a = DM.new [[1, 1], [-1, 2], [2, 1 :: Double]]
      nlp = nlpSX [("x", x), ("f", 0.5 * C.mtimesList [C.transpose x, SX.new h, x] + C.mtimes (SX.new (C.transpose g :: DM)) x), ("g", C.mtimes (SX.new a) x)]
  forM_ solvers $ \s -> unless (sin_ "daqp" s) $ do
    let o = if "ipopt" `isInfixOf` sname s then with s [("ipopt.fixed_variable_treatment", v "make_constraint")] else sopts s
        warm = if sin_ "qrqp" s then [("x0", col [1, 1]), ("lam_g0", col [1, 1, 0])] else []
        i = inp ([("lbx", lbx), ("ubx", ubx), ("lbg", rep (-inf) 3), ("ubg", col [2, 2, 3])] ++ warm)
    forM_ [1 :: Int, 2] $ \_ -> do
      let solver = C.nlpsolWith "mysolver" (sname s) nlp o
      out <- call solver i
      checks s (show s) out

pathological :: (SX -> SX -> [(String, SX)]) -> [(String, DM)] -> DM -> Maybe DM -> IO ()
pathological nlpOf i xref lamx = do
  x <- SX.sym "x"
  y <- SX.sym "y"
  forM_ solvers $ \s -> do
    out <- call (solverFor s (nlpSX (("x", C.vcat [x, y]) : nlpOf x y))) (inp i)
    chk (out ! "f") (col [0]) 7 (sname s)
    chk (out ! "x") xref 7 (sname s)
    forM_ lamx $ \l -> notBonmin s $ chk (out ! "lam_x") l 7 (sname s)

signCase :: Function.Function -> Function.Function -> Double -> Double -> IO ()
signCase ref solver lb ub = checkLight solver ref (positional solver (inp [("lbg", dd lb), ("ubg", dd ub)])) 9 ""

gaussNewton :: String -> String -> Bool -> [(String, Value)] -> IO ()
gaussNewton plugin err symmetricOk extra = do
  requireNlpsol plugin
  when (plugin == "sqpmethod") $ requireConic "qrqp"
  x <- SX.symVec"x" 3
  p <- SX.symVec"x" 0
  lamF <- SX.sym "x"
  lamG <- SX.symVec"x" 0
  let f1 = sin x - SX.new (col [1, 2, 3]) * C.vcat [x C.! 2, 0, 0]
      j1 = C.jacobian f1 x :: SX
      gn1 = lamF * (if symmetricOk then C.triu (C.mtimes (C.transpose j1) j1) else C.mtimes (C.transpose j1) j1)
      fobj1 = 0.5 * C.dot f1 f1
  assertThrows err (evaluate (C.nlpsolWith "solver" plugin (nlpSX [("x", x), ("f", fobj1)])
                                (dict [("hess_lag", v (Function.new "GN" [x, p, lamF, lamG] [gn1]))])))
  let f2 = sin (x - SX.new (col [0.22, 0.72, 0.2])) - SX.new (col [0.1, 0.5, 0.99])
      j2 = C.jacobian f2 x :: SX
      fobj = 0.5 * C.dot f2 f2
      jtj = C.mtimes (C.transpose j2) j2
      gn = Function.new "GN" [x, p, lamF, lamG] [lamF * (if symmetricOk then jtj else C.triu jtj)]
      s1 = C.nlpsolWith "solver" plugin (nlpSX [("x", x), ("f", fobj)]) (dict (("hess_lag", v gn) : extra))
      s2 = C.nlpsolWith "solver" plugin (nlpSX [("x", x), ("f", fobj)]) (dict extra)
  _ <- call s1 (inp [])
  iterCount s1 >>= assertEqual "iter_count GN" 6
  _ <- call s2 (inp [])
  iterCount s2 >>= assertEqual "iter_count exact" 9

overconstrained :: (SX -> [SX]) -> Int -> Int -> IO ()
overconstrained g fdig xdig = do
  x <- SX.sym "x"
  forM_ solvers $ \s -> do
    out <- call (solverFor s (nlpSX [("x", x), ("f", (x - 1) ** 2), ("g", C.vcat (g x))]))
             (inp [("lbx", col [-10]), ("ubx", col [10]), ("lbg", col [-10, -10, -10]), ("ubg", col [10, 10, 10])])
    almost (el (out ! "f") 0) 0 fdig (sname s)
    almost (el (out ! "x") 0) 1 xdig (sname s)

degenerate :: (SX -> SX -> [SX]) -> DM -> DM -> IO ()
degenerate g lbg ubg = do
  x <- SX.sym "x"
  y <- SX.sym "y"
  forM_ solvers $ \s -> do
    out <- call (solverFor s (nlpSX [("x", C.vcat [x, y]), ("f", 0), ("g", C.vcat (g x y))]))
             (inp [("lbx", col [-10, -10]), ("ubx", col [10, 10]), ("lbg", lbg), ("ubg", ubg)])
    almost (el (out ! "x") 0) (el (out ! "x") 1) 10 (sname s)
