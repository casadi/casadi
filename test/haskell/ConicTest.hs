-- | Port of test/dotnet/ConicTest.cs (test/python/conic.py)
module ConicTest (tests) where

import CasadiTest
import qualified Casadi as C
import qualified Casadi.DM as DM
import qualified Casadi.SX as SX
import qualified Casadi.MX as MX
import qualified Casadi.Function as Function
import qualified Casadi.Opti as Opti
import qualified Casadi.OptiSol as OptiSol
import qualified Casadi.Sparsity as Sparsity
import Casadi (DM, MX, SX, Sparsity, Value, (.<=))
import Control.Monad (forM_, unless, when)
import Data.List (isInfixOf)
import qualified Data.Map.Strict as Map
import Data.Maybe (fromMaybe)
import System.Environment (lookupEnv)
import System.IO.Unsafe (unsafePerformIO)

inf :: Double
inf = 1 / 0

-- | One row of the solver table: plugin, options, capabilities
data Cn = Cn
  { cname :: String
  , copts :: Map.Map String Value
  , cflags :: [String]
  , cless :: Int
  }

instance Show Cn where
  show c = cname c ++ " " ++ show (copts c)

has :: String -> Cn -> Bool
has k c = k `elem` cflags c

v :: C.ToValue a => a -> Value
v = C.toValue

dict :: [(String, Value)] -> Map.Map String Value
dict = Map.fromList

enabled :: String -> Bool -> Bool
enabled skipVar avail = avail && unsafePerformIO (fmap (== Nothing) (lookupEnv skipVar))

{-# NOINLINE conics #-}
conics :: [Cn]
conics = concat
  [ [ Cn "nlpsol" (dict [("nlpsol", v "ipopt"), ("nlpsol_options.ipopt", v ipoptO)]) ["quadratic", "dual"] 0
    | enabled "SKIP_IPOPT_TESTS" (C.hasNlpsol "ipopt") ]
  , [ Cn "qpoases" (dict [("printLevel", v "low")]) ["quadratic", "dual"] 0 | enabled "SKIP_QPOASES_TESTS" (C.hasConic "qpoases") ]
  , [ Cn "osqp" (dict [("osqp", v (dict [("alpha", v (1 :: Int)), ("eps_abs", v (1e-8 :: Double)), ("eps_rel", v (1e-8 :: Double))]))])
        ["quadratic", "dual"] 0 | enabled "SKIP_OSQP_TESTS" (C.hasConic "osqp") ]
  , [ Cn "superscs" (dict [("superscs", v (dict [("eps", v (1e-9 :: Double)), ("do_super_scs", v (1 :: Int)), ("verbose", v (0 :: Int))]))])
        ["quadratic", "dual", "soc"] 0 | enabled "SKIP_SUPERSCS_TESTS" (C.hasConic "superscs") ]
  , [ Cn "clp" (dict [("verbose", v True)]) ["dual"] 0 | enabled "SKIP_CLP_TESTS" (C.hasConic "clp") ]
  , [ Cn "cbc" (dict [("verbose", v True)]) ["dual", "binary", "discrete", "sos"] 0 | enabled "SKIP_CBC_TESTS" (C.hasConic "cbc") ]
  , [ Cn "qrqp" (dict [("max_iter", v (20 :: Int)), ("print_header", v False), ("print_iter", v False)]) ["quadratic", "dual"] 0
    | enabled "SKIP_QRQP_TESTS" (C.hasConic "qrqp") ]
  , [ Cn "proxqp" (dict [("proxqp", v (dict [("eps_abs", v (1e-11 :: Double)), ("max_iter", v (1e4 :: Double)), ("backend", v b)]))])
        ["quadratic", "dual"] 0
    | enabled "SKIP_PROXQP_TESTS" (C.hasConic "proxqp"), b <- ["sparse", "dense"] ]
  , [ Cn "highs" (dict [("highs", v (dict [("primal_feasibility_tolerance", v (1e-7 :: Double)), ("solver", v "choose"),
                                             ("output_flag", v False), ("ipm_iteration_limit", v (50000 :: Int))]))])
        ["quadratic", "dual", "discrete"] 0 | enabled "SKIP_HIGHS_TESTS" (C.hasConic "highs") ]
  , [ Cn "daqp" (dict [("daqp", v (dict []))]) ["quadratic", "dual", "binary"] 0 | enabled "SKIP_DAQP_TESTS" (C.hasConic "daqp") ]
  , [ Cn "piqp" (dict [("piqp", v (dict [("kkt_solver", v k)]))]) ["quadratic"] 0
    | enabled "SKIP_PIQP_TESTS" (C.hasConic "piqp"), k <- ["sparse_ldlt", "dense_cholesky"] ]
  ]
  where
    ipoptO = dict [("fixed_variable_treatment", v "relax_bounds"), ("jac_c_constant", v "yes"), ("jac_d_constant", v "yes"),
                   ("hessian_constant", v "yes"), ("tol", v (1e-12 :: Double)), ("print_level", v (0 :: Int))]
-- Commercial solvers (cplex, gurobi, xpress, mosek) and worhp/ooqp/qpalm: no license or plugin here; left out

col :: [Double] -> DM
col = DM.new

dm :: [[Double]] -> DM
dm = DM.new

at :: DM -> Int -> Double
at x i = DM.nonzeros (C.densify x :: DM) !! i

assertAlmost :: Double -> Double -> Int -> String -> IO ()
assertAlmost a b places msg =
  assertBool (msg ++ ": " ++ show a ++ " != " ++ show b ++ " within " ++ show places ++ " places") (abs (a - b) <= 0.5 * 10 ^^ negate places)

hA :: DM -> DM -> Map.Map String Sparsity
hA h a = Map.fromList [("h", DM.sparsity h), ("a", DM.sparsity a)]

solverIn :: DM -> DM -> DM -> DM -> DM -> Maybe DM -> Maybe DM -> Map.Map String DM
solverIn h g a lbx ubx lba uba =
  Map.fromList ([("h", h), ("g", g), ("a", a), ("lbx", lbx), ("ubx", ubx)] ++ [("lba", x) | Just x <- [lba]] ++ [("uba", x) | Just x <- [uba]])

call :: Function.Function -> Map.Map String DM -> IO (Map.Map String DM)
call f m = C.orThrow (Function.call f m)

(!) :: Map.Map String DM -> String -> DM
m ! k = fromMaybe (error ("no output " ++ k)) (Map.lookup k m)

stat :: Function.Function -> String -> IO Value
stat f k = (Map.! k) <$> Function.stats f

success :: Function.Function -> IO Bool
success f = (== C.VBool True) <$> stat f "success"

statStr :: Function.Function -> String -> IO String
statStr f k = stat f k >>= \x -> return $ case x of
  C.VString s -> s
  _ -> show x

checkSerialize :: Function.Function -> Map.Map String DM -> IO ()
checkSerialize f inputs = do
  let f2 = Function.deserialize (Function.serializeWith f (dict [("debug", v True)]))
  a <- call f inputs
  b <- call f2 inputs
  assertEqual "name_out" (Function.nameOut f) (Function.nameOut f2)
  forM_ (Function.nameOut f) $ \k -> checkArrayTol 1e-16 k (a ! k) (b ! k)

conicFor :: Cn -> String -> Map.Map String Sparsity -> Map.Map String Value -> Function.Function
conicFor c name sp extra = C.conicWith name (cname c) sp (Map.union extra (copts c))

ld :: Cn -> Int -> Int
ld c d = max 1 (d - cless c)

tests :: [Test]
tests =
  [ test "Conic.test_opti" $
      forM_ conics $ \c -> unless (cname c `elem` ["qrqp", "daqp"]) $ do
        opti <- Opti.newWith "conic"
        x <- Opti.variable opti
        Opti.minimize opti x
        Opti.subjectTo opti (MX.new (-2 :: Double) .<= (x .<= MX.new (2 :: Double)))
        Opti.solverWith opti (cname c) (copts c) Map.empty
        sol <- Opti.solve opti
        xv <- OptiSol.value sol x
        checkArrayTol (0.5e-5) (cname c) xv (DM.new (-2 :: Double))
  , test "Conic.test_sos" $ do
      let h = DM.newWith 4 4
          g = col [-1, -2, -3, -1]
          a = dm [[-1, 1, 1, 10], [1, -3, 1, 0], [0, 1, 0, -3.5]]
          sin_ = solverIn h g a (col [0, 0, 0, 2]) (col [40, inf, inf, 3]) (Just (col [-inf, -inf, 0])) (Just (col [20, 30, 0]))
          disc = v [False, True, True, True]
      forM_ conics $ \c -> when (has "discrete" c) $ do
        out <- call (conicFor c "mysolver" (hA h a) (dict [("discrete", disc)])) sin_
        checkArray (out ! "x") (col [29, 7, 22, 2])
        when (has "sos" c) $ do
          let sos = dict [("discrete", disc), ("sos_groups", v [[2, 3 :: Int]])]
          out2 <- call (conicFor c "mysolver" (hA h a) sos) sin_
          checkArray (out2 ! "x") (col [40, 7, 0, 2])
          let solver3 = conicFor c "mysolver" (hA h a) (Map.insert "sos_weights" (v [[25, 18 :: Double]]) sos)
          out3 <- call solver3 sin_
          checkArray (out3 ! "x") (col [40, 7, 0, 2])
          checkSerialize solver3 sin_
  , test "Conic.test_milp" $ do
      let h = DM.newWith 2 2
          g = col [-1, -1]
          a = dm [[-2, 2], [-8, 10]]
          sin_ = solverIn h g a (col [0, 0]) (col [inf, inf]) (Just (col [1, -inf])) (Just (col [inf, 13]))
      forM_ conics $ \c -> when (has "discrete" c) $ do
        let solver = conicFor c "mysolver" (hA h a) (dict [("discrete", v [True, True])])
        out <- call solver sin_
        checkArray (out ! "x") (col [1, 2])
        checkArray (out ! "cost") (col [-3])
        checkSerialize solver sin_
      let h3 = DM.newWith 3 3
          a3 = dm [[-2, 2, 0], [-8, 10, 0], [0, 0, 7]]
          sin3 = solverIn h3 (col [-1, -1, -5]) a3 (col [0, 0, -5]) (col [inf, inf, 5]) (Just (col [1, -inf, -28])) (Just (col [inf, 13, 28]))
      forM_ conics $ \c -> when (has "discrete" c) $ do
        out <- call (conicFor c "mysolver" (hA h3 a3) (dict [("discrete", v [True, True, False])])) sin3
        checkArray (out ! "x") (col [1, 2, 4])
        checkArray (out ! "cost") (col [-23])
  , test "Conic.test_general_unconstrained" $ do
      let h = C.sparsify (dm [[1, 0], [0, 1]]) :: DM
          a = DM.zerosWith 0 2
          sin_ = solverIn h (col [-0.7, -2.3]) a (col [-inf, -inf]) (col [inf, inf]) (Just (DM.zerosWith 0 1)) (Just (DM.zerosWith 0 1))
      forM_ conics $ \c -> when (has "quadratic" c) $ do
        let solver = conicFor c "mysolver" (hA h a) Map.empty
        out <- call solver sin_
        success solver >>= assertBool (cname c)
        assertAlmost (at (out ! "x") 0) 0.7 (ld c 6) (cname c)
        assertAlmost (at (out ! "x") 1) 2.3 (ld c 6) (cname c)
        checkSerialize solver sin_
  , test "Conic.test_general_convex_dense" $ do
      let h = dm [[1, -1], [-1, 2]]
          a = dm [[1, 1], [-1, 2], [2, 1]]
          sin0 = solverIn h (col [-2, -6]) a (col [0, 0]) (col [inf, inf]) (Just (col [-inf, -inf, -inf])) (Just (col [2, 2, 3]))
      forM_ conics $ \c -> when (has "quadratic" c && cname c `notElem` ["nlpsol", "daqp"]) $ do
        let solver = conicFor c "mysolver" (hA h a) Map.empty
            s = cname c
            dual = has "dual" c
        out <- call solver sin0
        success solver >>= assertBool s
        statStr solver "unified_return_status" >>= assertEqual "status" "SOLVER_RET_SUCCESS"
        assertAlmost (at (out ! "x") 0) (2 / 3) (ld c 6) s
        assertAlmost (at (out ! "x") 1) (4 / 3) (ld c 6) s
        when dual $ do
          assertAlmost (at (out ! "lam_x") 0) 0 (ld c 6) s
          assertAlmost (at (out ! "lam_x") 1) 0 (ld c 6) s
          checkArrayTol (0.5 * 10 ^^ negate (ld c 6)) s (out ! "lam_a") (col [3 + 1 / 9, 4 / 9, 0])
        assertAlmost (at (out ! "cost") 0) (-8 - 2 / 9) (ld c 6) s
        out2 <- call solver (Map.insert "h" (h * 4) sin0)
        assertAlmost (at (out2 ! "x") 0) 1 (ld c 3) s
        assertAlmost (at (out2 ! "x") 1) 1 (ld c 3) s
        assertAlmost (at (out2 ! "cost") 0) (-6) (ld c 6) s
        when dual $ checkArrayTol (0.5 * 10 ^^ negate (ld c 2)) s (out2 ! "lam_a") (col [2, 0, 0])
        let sinLin = Map.insert "h" (DM.new (0 :: Double)) sin0
        out3 <- call solver sinLin
        assertAlmost (at (out3 ! "x") 0) (2 / 3) (ld c 6) s
        assertAlmost (at (out3 ! "x") 1) (4 / 3) (ld c 6) s
        assertAlmost (at (out3 ! "cost") 0) (-9 - 1 / 3) (ld c 6) s
        when dual $ checkArrayTol (0.5 * 10 ^^ negate (ld c 4)) s (out3 ! "lam_a") (col [10 / 3, 4 / 3, 0])
        let sinBox = Map.union (Map.fromList [("lba", col [-inf, -inf, -inf]), ("uba", col [inf, inf, inf]), ("ubx", DM.new (5 :: Double))]) sinLin
        out4 <- call solver sinBox
        assertAlmost (at (out4 ! "x") 0) 5 (ld c 6) s
        assertAlmost (at (out4 ! "x") 1) 5 (ld c 6) s
        assertAlmost (at (out4 ! "cost") 0) (-40) (ld c 5) s
        when dual $ do
          assertAlmost (at (out4 ! "lam_x") 0) 2 (ld c 6) s
          assertAlmost (at (out4 ! "lam_x") 1) 6 (ld c 6) s
  , test "Conic.test_general_convex_sparse" $ do
      let h = C.modify (C.diag (col [2, 1, 0.2, 0.7, 1.3]) :: DM) $ \m -> do
            C.writeAt2 m 1 2 (DM.new (0.1 :: Double))
            C.writeAt2 m 2 1 (DM.new (0.1 :: Double))
          a = C.sparsify (dm [[1, 0, 0.1, 0.7, -1], [0.1, 2, -0.3, 4, 0.1]]) :: DM
          sin_ = solverIn h (col [-2, -6, 1, 0, 0]) a (col (replicate 5 0)) (col (replicate 5 inf)) (Just (col [-inf])) (Just (col [2, 2]))
      forM_ conics $ \c -> when (has "quadratic" c) $ do
        out <- call (conicFor c "mysolver" (hA h a) Map.empty) sin_
        let tol = 0.5 * 10 ^^ negate (ld c 6)
        checkArrayTol tol (cname c) (out ! "x") (col [0.873908, 0.95630465, 0, 0, 0])
        when (has "dual" c) $ do
          checkArrayTol tol (cname c) (out ! "lam_x") (col [0, 0, -0.339076, -10.0873907, -0.252185])
          checkArrayTol tol (cname c) (out ! "lam_a") (col [0, 2.52184767])
        assertAlmost (at (out ! "cost") 0) (-6.264669320767) (ld c 6) (cname c)
  -- test_general_nonconvex_dense: skipped in C# too (positional dict argument); a type error in Haskell
  , test "Conic.test_equality" $ do
      let h = dm [[1, -1], [-1, 2]]
          g = col [-2, -6]
          a = dm [[1, 1], [-1, 2], [2, 1]]
          sp = Map.fromList [("h", DM.sparsity h), ("a", Sparsity.denseWith 3 2)]
      forM_ conics $ \c -> when (has "quadratic" c && not (any (`isInfixOf` cname c) ["ooqp", "proxqp"])) $ do
        let solver = conicFor c "mysolver" sp Map.empty
            s = cname c
            sin_ = solverIn h g a (col [0.5, 0]) (col [0.5, inf]) (Just (col [-inf, -inf, -inf])) (Just (col [2, 2, 3]))
        out <- call solver sin_
        assertAlmost (at (out ! "x") 0) 0.5 (ld c 6) s
        assertAlmost (at (out ! "x") 1) 1.25 (ld c 6) s
        when (has "dual" c) $ do
          assertAlmost (at (out ! "lam_x") 0) 4.75 (ld c 6) s
          assertAlmost (at (out ! "lam_x") 1) 0 (ld c 6) s
          checkArrayTol (0.5 * 10 ^^ negate (ld c 6)) s (out ! "lam_a") (col [0, 2, 0])
        assertAlmost (at (out ! "cost") 0) (-7.4375) (ld c 6) s
        let sin2 = solverIn h g a (col [-inf, -inf]) (col [inf, inf]) (Just (col [2, -inf, -inf])) (Just (col [2, inf, inf]))
        out2 <- call solver sin2
        assertAlmost (at (out2 ! "x") 0) 0.4 (ld c 4) s
        assertAlmost (at (out2 ! "x") 1) 1.6 (ld c 4) s
        when (has "dual" c) $ checkArrayTol (0.5 * 10 ^^ negate (ld c 5)) s (out2 ! "lam_a") (col [3.2, 0, 0])
        assertAlmost (at (out2 ! "cost") 0) (-8.4) (ld c 5) s
  , test "Conic.test_degenerate_hessian" $ do
      let h = C.sparsify (dm [[1, -1, 0], [-1, 2, 0], [0, 0, 0]]) :: DM
          a = dm [[1, 1, 1]]
          sin_ = solverIn h (col [-2, -6, 1]) a (col [-10]) (col [10]) (Just (col [0.5])) (Just (col [0.5]))
      forM_ conics $ \c -> when (has "quadratic" c && cname c `notElem` ["qrqp", "daqp"]) $ do
        out <- call (conicFor c "mysolver" (hA h a) (dict [("dump_in", v True)])) sin_
        let tol = 0.5 * 10 ^^ negate (ld c 4)
        checkArrayTol tol (cname c) (out ! "x") (col [5.5, 5, -10])
        when (has "dual" c) $ do
          checkArrayTol tol (cname c) (out ! "lam_x") (col [0, 0, -2.5])
          checkArrayTol tol (cname c) (out ! "lam_a") (col [1.5])
        assertAlmost (at (out ! "cost") 0) (-38.375) (ld c 5) (cname c)
  , test "Conic.test_no_inequality" $ do
      let h = dm [[1, -1], [-1, 2]]
          a = dm [[1, 1]]
          sin_ = solverIn h (col [-2, -6]) a (col [-10]) (col [10]) (Just (col [0.5])) (Just (col [0.5]))
      forM_ conics $ \c -> when (has "quadratic" c) $ do
        out <- call (conicFor c "mysolver" (hA h a) Map.empty) sin_
        let s = cname c
        assertAlmost (at (out ! "x") 0) (-0.5) (ld c 6) s
        assertAlmost (at (out ! "x") 1) 1 (ld c 6) s
        when (has "dual" c) $ checkArrayTol (0.5 * 10 ^^ negate (ld c 6)) s (out ! "lam_a") (col [3.5])
        assertAlmost (at (out ! "cost") 0) (-3.375) (ld c 6) s
  , test "Conic.test_no_A" $ do
      let h = dm [[1, -1], [-1, 2]]
          a = DM.newWith 0 2
          sin_ = solverIn h (col [-2, -6]) a (col [-10]) (col [10]) (Just (DM.newWith 0 1)) (Just (DM.newWith 0 1))
      forM_ conics $ \c -> when (has "quadratic" c) $ do
        out <- call (conicFor c "mysolver" (hA h a) Map.empty) sin_
        checkArrayTol (0.5 * 10 ^^ negate (ld c 3)) (cname c) (out ! "x") (col [10, 8])
        when (has "dual" c) $ checkArrayTol (0.5 * 10 ^^ negate (ld c 4)) (cname c) (out ! "lam_x") (col [0, 0])
        assertAlmost (at (out ! "cost") 0) (-34) (ld c 5) (cname c)
  , test "Conic.test_standard_form" $ do
      let h = dm [[1, -1], [-1, 2]]
          a = dm [[1, 1]]
          sin_ = solverIn h (col [-2, -6]) a (col [-10]) (col [10]) (Just (col [-inf])) (Just (col [1]))
      forM_ conics $ \c -> when (has "quadratic" c) $ do
        out <- call (conicFor c "mysolver" (hA h a) Map.empty) sin_
        checkArrayTol (0.5 * 10 ^^ negate (ld c 3)) (cname c) (out ! "x") (col [-0.2, 1.2])
        when (has "dual" c) $ checkArrayTol (0.5 * 10 ^^ negate (ld c 5)) (cname c) (out ! "lam_a") (col [3.4])
        assertAlmost (at (out ! "cost") 0) (-5.1) (ld c 5) (cname c)
  , test "Conic.test_badscaling" $ do
      let n = 50
          h = C.diag (col [fromIntegral i + 1 | i <- [0 .. n - 1 :: Int]]) :: DM
          x0 = col [fromIntegral i | i <- [0 .. n - 1 :: Int]]
          g = -(C.mtimes h x0 :: DM)
          a = DM.newWith 0 n
          sin_ = solverIn h g a (col (replicate n (-1000))) (col (replicate n 1000)) Nothing Nothing
      forM_ conics $ \c -> when (has "quadratic" c && cname c /= "superscs") $ do
        out <- call (conicFor c "mysolver" (hA h a) Map.empty) sin_
        checkArrayTol (0.5 * 10 ^^ negate (ld c 2)) (show c) (out ! "x") x0
        let ref = -0.5 * DM.toDouble (C.mtimesList [C.transpose x0, h, x0 :: DM])
        assertAlmost (at (out ! "cost") 0) ref (ld c 3) (cname c)
  , test "Conic.test_redundant" $ do
      let h = dm [[1, -1, 0], [-1, 2, 0], [0, 0, 0]]
          aa = [1, 0, 1]
          ab = [0, 1, -2]
      forM_ [(0, 2), (1, 1), (0.1, 0.6)] $ \(w0, w1) -> do
        let a = dm [aa, ab, zipWith (\p q -> p * w0 + q * w1) aa ab]
            sin_ = solverIn h (col [-2, -6, 1]) a (col [-10]) (col [10]) (Just (col [0, 0, 0])) (Just (col [0.5, 0.3, w0 * 0.5 + w1 * 0.3]))
        forM_ conics $ \c -> when (has "quadratic" c && cname c /= "daqp") $ do
          out <- call (conicFor c "qpsol" (hA h a) Map.empty) sin_
          let tol = 0.5 * 10 ^^ negate (ld c 6)
          checkArrayTol tol (cname c) (out ! "x") (col [-0.19230768069, 1.6846153915, 0.692307690769276])
          assertAlmost (at (out ! "cost") 0) (-5.850384678537) (ld c 5) (cname c)
          when (has "dual" c) $
            checkArrayTol tol (cname c) (C.mtimes (C.transpose a) (out ! "lam_a")) (col [3.876923073076, 2.4384615365384965, -1])
  , test "Conic.test_linear" $ do
      let h = DM.newWith 2 2
          a = dm [[-1, 1], [1, 1], [1, -2]]
          sin_ = solverIn h (col [2, 1]) a (col [-inf, 0]) (col [inf, inf]) (Just (col [-inf, 2, -inf])) (Just (col [1, inf, 4]))
      forM_ conics $ \c -> when (cname c /= "daqp") $ do
        let solver = conicFor c "mysolver" (hA h a) Map.empty
            tol = 0.5 * 10 ^^ negate (ld c 5)
        checkSerialize solver sin_
        out <- call solver sin_
        checkArrayTol tol (cname c) (out ! "x") (col [0.5, 1.5])
        when (has "dual" c) $ do
          checkArrayTol tol (cname c) (out ! "lam_x") (col [0, 0])
          checkArrayTol tol (cname c) (out ! "lam_a") (col [0.5, -1.5, 0])
        assertAlmost (at (out ! "cost") 0) 2.5 (ld c 5) (cname c)
  , test "Conic.test_linear2" $ do
      let h = DM.newWith 2 2
          a = dm [[-1, 1], [1, 1], [1, -2]]
          sin_ = solverIn h (col [2, 1]) a (col [-inf, 3]) (col [inf, 3]) (Just (col [-inf, 2, -inf])) (Just (col [1, inf, 4]))
      forM_ conics $ \c -> when (cname c `notElem` ["daqp", "nlpsol"]) $ do
        out <- call (conicFor c "msyolver" (hA h a) Map.empty) sin_
        let tol = 0.5 * 10 ^^ negate (ld c 5)
        checkArrayTol tol (cname c) (out ! "x") (col [2, 3])
        when (has "dual" c) $ do
          checkArrayTol tol (cname c) (out ! "lam_x") (col [0, -3])
          checkArrayTol tol (cname c) (out ! "lam_a") (col [2, 0, 0])
        assertAlmost (at (out ! "cost") 0) 7 (ld c 5) (cname c)
  , test "Conic.test_overconstrained" $ do
      x <- SX.sym "x"
      let qp = Map.fromList [("x", x), ("f", (x - 1) ** 2), ("g", C.vcat [x, x, x])]
      forM_ conics $ \c -> when (has "quadratic" c) $ do
        let solver = C.qpsolWith "mysolver" (cname c) qp (copts c)
        out <- call solver (Map.fromList [("lbx", col [-10]), ("ubx", col [10]), ("lbg", col [-10, -10, -10]), ("ubg", col [10, 10, 10]), ("x0", col [0])])
        assertAlmost (at (out ! "f") 0) 0 9 (cname c)
        assertAlmost (at (out ! "x") 0) 1 5 (cname c)
    , test "Conic.test_binary" $ do
      DM.rng 1
      let n = 10
          m = 8
          ms = 5
      x <- MX.symVec"x" n
      mm <- DM.randWith n n
      f <- (* 100) <$> DM.randWith n 1
      a <- DM.randWith m n
      bupper <- (* 20) <$> DM.randWith m 1
      blower <- (* (-20)) <$> DM.randWith m 1
      let h = C.mtimes mm (C.transpose mm) * 0.5 :: DM
          disc = v [i < ms | i <- [0 .. n - 1]]
          sin_ = Map.fromList [("lbx", col [if i < ms then 0 else -10 | i <- [0 .. n - 1]]),
                               ("ubx", col [if i < ms then 1 else 10 | i <- [0 .. n - 1]]), ("lbg", blower), ("ubg", bupper)]
          gx = C.mtimes (MX.new a) x :: MX
          lin = C.mtimes (MX.new (C.transpose f :: DM)) x :: MX
      forM_ conics $ \c -> when (has "binary" c) $ do
        when (cname c /= "daqp") $ do
          _ <- call (C.qpsolWith "solver" (cname c) (Map.fromList [("f", lin), ("x", x), ("g", gx)]) (Map.insert "discrete" disc (copts c))) sin_
          return ()
        when (has "quadratic" c && cname c /= "highs") $ do
          let obj = C.mtimesList [C.transpose x, MX.new h, x] * 0.5 + lin :: MX
          _ <- call (C.qpsolWith "solver" (cname c) (Map.fromList [("f", obj), ("x", x), ("g", gx)]) (Map.insert "discrete" disc (copts c))) sin_
          return ()
  , test "Conic.test_SOCP" $ do
      requireNlpsol "ipopt"
      x <- MX.sym "x"
      y <- MX.sym "y"
      z <- MX.sym "z"
      let xy = C.vcat [x, y]
          qpsol c h vars f = C.qpsolWith "msyolver" (cname c) (Map.fromList [("h", h), ("x", vars), ("f", f)]) (Map.insert "verbose" (v True) (copts c))
          tol d = 0.5 * 10 ^^ negate (d :: Int)
      forM_ conics $ \c -> when (has "soc" c) $ do
        let s5 = sqrt 5
        res <- call (qpsol c (C.soc (C.vcat [x - 5, y - 7]) (4 :: MX) :: MX) xy (x * 2 + y)) Map.empty
        checkArrayTol (tol 7) (cname c) (res ! "x") (col [5 - 8 / s5, 7 - 4 / s5])
        checkArrayTol (tol 7) (cname c) (res ! "f") (DM.new (10 - 16 / s5 + 7 - 4 / s5 :: Double))
        let a = 1.3
            xs = -(8 * sqrt (5 - a * a) + 4 * a ** 3 - 20 * a) / (a ** 4 - 6 * a * a + 5)
            ys = 4 * sqrt (5 - a * a) / (a * a - 5)
        res2 <- call (qpsol c (C.soc xy (x * MX.new a + 4) :: MX) xy (x * 2 + y)) Map.empty
        checkArrayTol (tol 5) (cname c) (res2 ! "f") (DM.new (2 * xs + ys))
        checkArrayTol (tol 5) (cname c) (res2 ! "x") (col [xs, ys])
        let h3 = C.dcat [C.soc (C.vcat [x - 5, y - 7]) (4 :: MX), C.soc (C.vcat [x / 6, y / 5]) (1 :: MX)] :: MX
        res3 <- call (qpsol c h3 xy (x * 2 + y)) Map.empty
        checkArrayTol (tol 5) (cname c) (res3 ! "x") (col [1.655450403084473, 4.805919456574478])
  , test "Conic.test_no_success" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      let qp = Map.fromList [("x", C.vcat [x, y]), ("f", x - y), ("g", C.vcat [x + 1, x - 2])]
          args = Map.fromList [("x0", 0), ("lbg", 0), ("ubg", 0), ("lbx", col [-10, -10]), ("ubx", col [10, 10])]
      forM_ conics $ \c -> do
        let solver = C.qpsolWith "solver" (cname c) qp (Map.insert "error_on_fail" (v False) (copts c))
        _ <- call solver args
        success solver >>= assertBool (cname c) . not
        let solver2 = C.qpsolWith "solver" (cname c) qp (Map.insert "error_on_fail" (v True) (copts c))
        assertThrows "process" (call solver2 args)
  , test "Conic.test_expand" $ do
      requireConic "osqp"
      x <- MX.sym "x"
      let qp = Map.fromList [("x", x), ("f", x - 1)]
      assertBool "MX" (Function.isA (Function.findFunction (C.qpsol "solver" "osqp" qp) "solver_qp") "MXFunction")
      assertBool "SX" (Function.isA (Function.findFunction (C.qpsolWith "solver" "osqp" qp (dict [("expand", v True)])) "solver_qp") "SXFunction")
  , test "Conic.test_ipqp_status_init" $ ipqpLike "ipqp" $ \solver res -> do
      success solver >>= assertBool "success"
      checkArrayTol 0.5e-6 "" (res ! "x") (col [2 / 3, 4 / 3])
  , test "Conic.test_qrqp_iter_count" $ ipqpLike "qrqp" $ \solver _ -> do
      success solver >>= assertBool "success"
      it <- stat solver "iter_count"
      case it of
        C.VInt k -> assertBool "iter_count > 0" (k > 0)
        other -> assertBool ("iter_count: " ++ show other) False
  , test "Conic.test_proxqp_mixed_multipliers" $ do
      requireConic "proxqp"
      let h = DM.eye 3
          a = dm [[1, 1, 0], [0, 1, -1], [1, 0, 1]]
      forM_ ["sparse", "dense"] $ \backend -> do
        let solver = C.conicWith "solver" "proxqp" (hA h a) (dict [("proxqp", v (dict [("eps_abs", v (1e-11 :: Double)), ("backend", v backend)]))])
        res <- call solver (Map.fromList [("h", h), ("g", col [0, -2, 1]), ("a", a), ("lba", col [-inf, -0.5, 1.8]), ("uba", col [1.5, -0.5, inf])])
        checkArrayTol 0.5e-6 backend (res ! "x") (col [0.7, 0.6, 1.1])
        checkArrayTol 0.5e-6 backend (res ! "lam_a") (col [0, 1.4, -0.7])
  , test "Conic.test_sensitivity" $ do
      requireConic "qrqp"
      x <- MX.symVec"x" 4
      p <- MX.symVec"p" 2
      g <- newRng 1
      let p0 = p C.! 0
          p1 = p C.! 1
          xi i = x C.! i
          k = MX.new
          hm = C.blockcat [[p0 + 2, k 0.5, 0, 0], [k 0.5, 3, p1, 0], [0, p1, 4, 0], [0, 0, 0, 1]] :: MX
          f = C.bilinWith hm x x * 0.5 + C.dot (C.vcat [p0 * (-5), 2, p1 - 5, 1]) x :: MX
          gg = C.vcat [xi 0 + p1 * xi 1 + xi 2, xi 0 - xi 2 + xi 3, xi 1 + p0 * xi 2]
          qp = Map.fromList [("x", x), ("p", p), ("f", f), ("g", gg)]
          args = Map.fromList [("lbg", C.vcat [k (-inf), p1 - 0.2, p0 + 0.3]), ("ubg", C.vcat [p0 + 1, p1 - 0.2, k inf]),
                               ("lbx", C.vcat [k (-inf), p1 * 1.5, k (-inf), k (-inf)]), ("ubx", k inf), ("p", p)]
          pv = col [0.7, 0.3]
          refS = C.nlpsolWith "ref" "sqpmethod" qp (dict [("qpsol", v "qrqp"), ("qpsol_options", v (dict [("print_iter", v False), ("print_header", v False)])),
                   ("print_iteration", v False), ("print_header", v False), ("print_status", v False), ("tol_pr", v (1e-14 :: Double)), ("tol_du", v (1e-14 :: Double))])
          r = Function.callSymbolic refS args :: Map.Map String MX
          rf = Function.new "R" [p] [r Map.! "x", r Map.! "f", r Map.! "lam_g", r Map.! "lam_x"]
      [_, _, lamG, lamX] <- C.orThrow (Function.call rf [pv])
      assertBool "active set" (at lamG 0 > 1e-3 && at lamG 2 < -1e-3 && abs (at lamG 1) > 1e-3 && at lamX 1 < -1e-3)
      forM_ conics $ \c -> when (has "quadratic" c && has "dual" c && cname c /= "nlpsol") $ do
        let digits = if cname c `elem` ["qrqp", "qpoases", "daqp", "ipqp"] then 7 else 4
            solver = C.qpsolWith "solver" (cname c) qp (Map.insert "sens_min_lam" (v (1e-6 :: Double)) (copts c))
            rs = Function.callSymbolic solver args :: Map.Map String MX
            ff = Function.new "F" [p] [rs Map.! "x", rs Map.! "f", rs Map.! "lam_g", rs Map.! "lam_x"]
        checkFunctionTol g (0.5 * 10 ^^ negate (digits - cless c)) ff rf [pv]
  , test "Conic.test_sensitivity_equality_zero_multiplier" $ do
      x <- MX.symVec"x" 3
      p <- MX.sym "p"
      g <- newRng 1
      let qp = Map.fromList [("x", x), ("p", p), ("f", C.sumsqr (x - p)), ("g", x C.! 1 - x C.! 0)]
          rf = Function.new "R" [p] [C.vcat [p, p, p]]
          args = Map.fromList [("p", p), ("lbg", 0), ("ubg", 0), ("lbx", C.vcat [MX.new (-inf), MX.new (-inf), p]), ("ubx", C.vcat [MX.new inf, MX.new inf, p])]
      forM_ conics $ \c -> when (has "quadratic" c && has "dual" c && cname c `notElem` ["nlpsol", "superscs"]) $ do
        let digits = if cname c `elem` ["qrqp", "qpoases", "daqp", "ipqp"] then 7 else 4
            o = Map.union (dict [("sens_min_lam", v (1e-6 :: Double)), ("sens_force_equality", v True)]) (copts c)
            rs = Function.callSymbolic (C.qpsolWith "solver" (cname c) qp o) args :: Map.Map String MX
        checkFunctionTol g (0.5 * 10 ^^ negate (digits - cless c)) (Function.new "F" [p] [rs Map.! "x"]) rf [DM.new (0.5 :: Double)]
  , test "Conic.test_postpone_expand" $ do
      requireConic "osqp"
      x <- MX.sym "x"
      let jac = Function.namedWith "jac_f" [x, MX.newWith 1 1] [x * 0.5] ["x", "out_r"] ["jac_r_x"] (dict [("always_inline", v True)])
          f = Function.namedWith "f" [x] [x ** 2] ["x"] ["r"] (dict [("custom_jacobian", v jac), ("jac_penalty", v (0 :: Int))])
          qp = Map.fromList [("x", x), ("f", C.apply1 f [x - 1])]
          cases = [ (dict [("print_time", v True)], 0.5, "MXFunction")
                  , (dict [("expand", v True), ("print_time", v True)], 2, "SXFunction")
                  , (dict [("print_time", v True), ("postpone_expand", v True)], 0.5, "MXFunction")
                  , (dict [("expand", v True), ("print_time", v True), ("postpone_expand", v True)], 0.5, "SXFunction") ]
      forM_ cases $ \(o, hv, cls) -> do
        let solver = C.qpsolWith "solver" "osqp" qp o
        _ <- call solver (Map.fromList [("x0", 2)])
        let sqp = Function.findFunction solver "solver_qp"
        r <- call sqp (Map.fromList [("x", 2)])
        checkArray (r ! "H") (DM.new (hv :: Double))
        assertBool cls (Function.isA sqp cls)
  -- test_hpipm, test_hpipm_timevarying: hpipm OCP structure tests, not ported (long; covered by the C#/Python suites)
  , test "Conic.test_qrqp_prints" $ do
      requireConic "qrqp"
      x <- MX.sym "x"
      let solver = C.qpsol "solver" "qrqp" (Map.fromList [("x", x), ("f", (x - 1) ** 2)])
      out <- captureStdout (C.orThrow (Function.call solver (Map.empty :: Map.Map String DM)))
      forM_ ["last_tau", "Converged"] $ \w -> assertBool ("expected " ++ w ++ " in:\n" ++ out) (w `isInfixOf` out)
  -- test_mosek_codegen_option_precision, test_mip_warmstart, test_iis_*: commercial solvers (mosek, xpress), no license here
  ]

-- | The QP of test_ipqp_status_init / test_qrqp_iter_count, solved by the given plugin
ipqpLike :: String -> (Function.Function -> Map.Map String DM -> IO ()) -> IO ()
ipqpLike plugin k = do
  requireConic plugin
  let h = dm [[1, -1], [-1, 2]]
      a = dm [[1, 1], [-1, 2], [2, 1]]
      solver = C.conicWith "solver" plugin (hA h a) (dict [("print_iter", v False), ("print_header", v False), ("print_info", v False)])
  res <- call solver (Map.fromList [("h", h), ("g", col [-2, -6]), ("a", a), ("lbx", 0), ("ubx", DM.new inf), ("lba", DM.new (-inf)), ("uba", col [2, 2, 3])])
  k solver res
