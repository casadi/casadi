-- | Port of test/dotnet/IntegrationTest.cs (test/python/integration.py)
module IntegrationTest (tests) where

import CasadiTest
import qualified Casadi as C
import qualified Casadi.DM as DM
import qualified Casadi.SX as SX
import qualified Casadi.MX as MX
import qualified Casadi.Function as Function
import qualified Casadi.Sparsity as Sparsity
import qualified Casadi.CodeGenerator as CodeGenerator
import Casadi (DM, SX, MX, Function, Value, (!), (!.), all_, range, ix, (.==), (.<))
import qualified Data.Map.Strict as Map
import Data.Map.Strict (Map)
import Control.Monad (forM, forM_, unless, when)
import Control.Exception (evaluate)
import Data.List (isPrefixOf, elemIndex)
import Data.Maybe (fromMaybe)

-- ---------------------------------------------------------------- helpers

type Opts = Map String Value

opts :: [(String, Value)] -> Opts
opts = Map.fromList

val :: C.ToValue a => a -> Value
val = C.toValue

-- | Later entries win
with :: Opts -> [(String, Value)] -> Opts
with o kv = Map.union (Map.fromList kv) o

data Intg = Intg {iname :: String, ifeatures :: [String], iopts :: Opts}

integrators :: [Intg]
integrators =
  [Intg "cvodes" ["ode"] (opts [("abstol", val (1e-15 :: Double)), ("reltol", val (1e-15 :: Double)), ("fsens_err_con", val True), ("quad_err_con", val False)]) | C.hasIntegrator "cvodes"]
    ++ [Intg "idas" ["dae", "ode"] (opts [("abstol", val (1e-15 :: Double)), ("reltol", val (1e-15 :: Double)), ("fsens_err_con", val True), ("calc_icB", val True)]) | C.hasIntegrator "idas"]
    ++ [ Intg "collocation" ["dae", "ode"] (opts [("rootfinder", val "newton"), ("number_of_finite_elements", val (18 :: Int))])
       , Intg "rk" ["ode"] (opts [("number_of_finite_elements", val (1000 :: Int))])
       , Intg "collocation" ["dae", "ode"] (opts [("number_of_finite_elements", val (18 :: Int)), ("simplify", val True), ("rootfinder", val "fast_newton")])
       , Intg "rk" ["ode"] (opts [("number_of_finite_elements", val (1000 :: Int)), ("simplify", val True)])
       , Intg "rosenbrock" ["dae", "ode"] (opts [("abstol", val (1e-12 :: Double)), ("reltol", val (1e-12 :: Double))])
       ]

data EvIntg = EvIntg {ename :: String, eopts :: Opts, events :: Bool, eventsDae :: Bool, eventsAdjoint :: Bool, edigits :: Int}

eventIntegrators :: [EvIntg]
eventIntegrators =
  [ EvIntg plugin (opts [("abstol", val (1e-12 :: Double)), ("reltol", val (1e-12 :: Double)), ("quad_err_con", val True), ("max_event_iter", val (20 :: Int))]) True False False 5
  | plugin <- ["cvodes", "idas"], C.hasIntegrator plugin ]
    ++ [ EvIntg "rk" (opts [("number_of_finite_elements", val (100 :: Int)), ("max_event_iter", val (20 :: Int))]) True False False 7
       , EvIntg "collocation" (opts [("number_of_finite_elements", val (20 :: Int)), ("max_event_iter", val (20 :: Int))]) True False False 7
       ]
    ++ [ EvIntg plugin (with o0 [("abstol", val (1e-11 :: Double)), ("reltol", val (1e-11 :: Double)), ("max_tape_steps", val (600 :: Int))]) True (plugin == "rosenbrock") True 8
       | (plugin, o0) <- [("erk", opts []), ("erk", opts [("method", val "rk4"), ("step_size", val (0.002 :: Double))]),
                          ("rosenbrock", opts []), ("rosenbrock", opts [("step_size", val (0.002 :: Double))])] ]

-- | numpy.linspace: i*step + start, last point exact
linspace :: Double -> Double -> Int -> [Double]
linspace a b n = [if i == n - 1 && n > 1 then b else fromIntegral i * step + a | i <- [0 .. n - 1]]
  where step = (b - a) / fromIntegral (n - 1)

-- | Python casadiTestCase.assertAlmostEqual: places after scaling large values
almost :: String -> Int -> Double -> Double -> IO ()
almost msg places first second
  | isNaN first && isNaN second = ok
  | first == second = ok
  | otherwise = do
      let n0 = max (abs first) (abs second)
          n = if n0 > 1e3 then 10 ^^ (floor (logBase 10 n0) :: Int) else 1
          diff = abs (first / n - second / n)
      assertBool (msg ++ " " ++ show first ++ " <-> " ++ show second ++ " [places=" ++ show places ++ "]")
        (diff < 0.5 * 10 ^^ negate places)

-- | Python checkarray(zr, zt, digits)
chk :: Int -> String -> DM -> DM -> IO ()
chk digits msg zr zt = do
  assertEqual (msg ++ ": size1") (DM.size1 zr) (DM.size1 zt)
  assertEqual (msg ++ ": size2") (DM.size2 zr) (DM.size2 zt)
  forM_ (zip3 [0 :: Int ..] (fullDM zr) (fullDM zt)) $ \(i, ra, rb) ->
    forM_ (zip3 [0 :: Int ..] ra rb) $ \(j, a, b) -> almost (msg ++ " at (" ++ show i ++ "," ++ show j ++ ")") digits b a

dmD :: Double -> DM
dmD = DM.new

col :: [Double] -> DM
col = DM.new

rows :: [[Double]] -> DM
rows = DM.new

num :: DM -> Double
num = DM.toDouble

callL :: Function -> [DM] -> IO [DM]
callL f xs = C.orThrow (Function.call f xs)

callD :: Function -> [(String, DM)] -> IO (Map String DM)
callD f kv = C.orThrow (Function.call f (Map.fromList kv))

callM :: Function -> [(String, MX)] -> Map String MX
callM f kv = Function.callSymbolic f (Map.fromList kv)

at :: Map String a -> String -> a
at m k = fromMaybe (error ("no key " ++ k)) (Map.lookup k m)

-- | A statistic as a number, read after the calls it reports on
statNum :: Function -> String -> IO Double
statNum f k = do
  st <- Function.stats f
  case Map.lookup k st of
    Just (C.VInt i) -> return (fromIntegral i)
    Just (C.VDouble d) -> return d
    Just (C.VBool b) -> return (if b then 1 else 0)
    r -> fail ("stat " ++ k ++ ": " ++ show r)

hasStat :: Function -> String -> IO Bool
hasStat f k = Map.member k <$> Function.stats f

jacobianOld :: Function -> Int -> Int -> Function
jacobianOld f i j =
  Function.factory f (Function.name f ++ "_jac") (Function.nameIn f)
    (("jac:" ++ Function.nameOutAt f j ++ ":" ++ Function.nameInAt f i) : Function.nameOut f)

hessianOld :: Function -> Int -> Int -> Function
hessianOld f i j =
  Function.factory f (Function.name f ++ "_hess") (Function.nameIn f)
    ( ("hess:" ++ Function.nameOutAt f j ++ ":" ++ Function.nameInAt f i ++ ":" ++ Function.nameInAt f i)
        : ("grad:" ++ Function.nameOutAt f j ++ ":" ++ Function.nameInAt f i)
        : Function.nameOut f )

-- | Inputs by name, 0 for the others
inputsOf :: Function -> [(String, DM)] -> [DM]
inputsOf f d = [fromMaybe (dmD 0) (lookup n d) | n <- Function.nameIn f]

isEmptyIn, isEmptyOut :: Function -> Int -> Bool
isEmptyIn f i = Sparsity.isEmpty (Function.sparsityIn f i)
isEmptyOut f i = Sparsity.isEmpty (Function.sparsityOut f i)

-- | checkfunction of helpers.py: outputs, Jacobian blocks and (scalar outputs) Hessian blocks agree.
-- Not ported: the seed-sparsity sweeps of check_evals (first/second order directional derivatives
-- for modified seed patterns); the AD tests cover those mechanisms.
checkfun :: Bool -> Bool -> Int -> String -> Function -> Function -> [DM] -> IO ()
checkfun jac hess digits fail_ trial solution inputs = do
  assertEqual (fail_ ++ ": n_out") (Function.nOut solution) (Function.nOut trial)
  assertEqual (fail_ ++ ": n_in") (Function.nIn solution) (Function.nIn trial)
  forM_ [1 :: Int, 2] $ \_ -> do
    to <- callL trial inputs
    so <- callL solution inputs
    forM_ (zip3 [0 ..] to so) $ \(i, a, b) ->
      unless (isEmptyOut trial i || isEmptyOut solution i) $
        chk digits (fail_ ++ ": output(" ++ show i ++ ": '" ++ Function.nameOutAt trial i ++ "')") a b
  when jac $
    forM_ [0 .. Function.nIn trial - 1] $ \i ->
      unless (isEmptyIn trial i || isEmptyIn solution i) $
        forM_ [0 .. Function.nOut trial - 1] $ \j -> do
          let tj = jacobianOld trial i j
              sj = jacobianOld solution i j
          assertEqual "jac n_out" (Function.nOut trial + 1) (Function.nOut tj)
          checkfun False False digits ("(" ++ fail_ ++ ").jacobian_old(" ++ show i ++ "," ++ show j ++ ")") tj sj inputs
  when hess $
    forM_ [0 .. Function.nIn trial - 1] $ \i ->
      unless (isEmptyIn trial i || isEmptyIn solution i) $
        forM_ [0 .. Function.nOut trial - 1] $ \j ->
          when (Sparsity.isScalar (Function.sparsityOut trial j) && Sparsity.isScalar (Function.sparsityOut solution j)) $ do
            let th = hessianOld trial i j
                sh = hessianOld solution i j
            assertEqual "hess n_out" (Function.nOut trial + 2) (Function.nOut th)
            checkfun False False digits ("(" ++ fail_ ++ ").hessian_old(" ++ show i ++ "," ++ show j ++ ")") th sh inputs

checkfunctionLight :: Function -> Function -> [DM] -> IO ()
checkfunctionLight = checkfun False False 9 ""

-- | check_serialize of helpers.py
checkSerialize :: Function -> [DM] -> IO ()
checkSerialize f inputs = do
  let f2 = Function.deserialize (Function.serializeWith f (opts [("debug", val True)]))
  a <- callL f inputs
  b <- callL f2 inputs
  forM_ (zip a b) $ \(x, y) -> chk 16 "serialize" x y

checkPure :: Function -> [DM] -> IO ()
checkPure f inputs = do
  a <- callL f inputs
  b <- callL f inputs
  forM_ (zip a b) $ \(x, y) -> chk 16 "pure" x y

checkThreadSafety :: Function -> [DM] -> IO ()
checkThreadSafety f = checkfunctionLight (Function.mapThreads f 20 "thread" 2) (Function.mapWith f 20 "thread")

transitionIn, transitionOut :: [String]
transitionIn = ["index", "t", "x", "z", "p", "u"]
transitionOut = ["post_x", "post_z"]

bounceTransition :: Int -> IO Function
bounceTransition nz = do
  x <- SX.symVec"x" 2
  z <- SX.symVec"z" nz
  p <- SX.sym "p"
  index <- SX.sym "index"
  t <- SX.sym "t"
  let u = SX.newWith 0 1
  return (Function.named "transition" [index, t, x, z, p, u] [C.vcat [x ! 0, negate p * x ! 1], z] transitionIn transitionOut)

-- | Central differences of the first output of g at v0
fdJacobian :: Function -> DM -> Double -> IO DM
fdJacobian g v0 h = do
  let n = DM.numel v0
  cols <- forM (C.horzsplit (DM.eye n) :: [DM]) $ \e -> do
    a <- head <$> callL g [v0 + e * dmD h]
    b <- head <$> callL g [v0 - e * dmD h]
    return ((a - b) / dmD (2 * h))
  return (C.hcat cols)

-- | Forward and adjoint Jacobians of o(v) at v0 agree
checkJacobian :: MX -> MX -> DM -> Int -> IO ()
checkJacobian o v v0 digits = do
  [jf] <- callL (Function.new "J" [v] [C.jtimes o v (MX.eye (MX.numel v)) :: MX]) [v0]
  [ja] <- callL (Function.new "J" [v] [C.transpose (C.jtimes4 o v (MX.eye (MX.numel o)) True :: MX) :: MX]) [v0]
  chk digits "fwd vs adj" jf ja

-- | Hessian of obj(v) at v0: forward and adjoint mode over the forward and adjoint gradients
checkHessian :: MX -> MX -> DM -> Int -> IO DM
checkHessian obj v v0 digits = do
  let n = MX.numel v
      gFwd = C.transpose (C.jtimes obj v (MX.eye n) :: MX) :: MX
      gAdj = C.jtimes4 obj v (MX.onesWith 1 1) True :: MX
      hs = [ C.jtimes gFwd v (MX.eye n), C.jtimes gAdj v (MX.eye n)
           , C.transpose (C.jtimes4 gFwd v (MX.eye n) True :: MX), C.transpose (C.jtimes4 gAdj v (MX.eye n) True :: MX) ] :: [MX]
  hv <- forM hs $ \h -> head <$> callL (Function.new "H" [v] [h]) [v0]
  forM_ (tail hv) $ \h -> chk digits "Hessian" (head hv) h
  return (head hv)

-- | Deterministic pseudo-random entries on a pattern
seedFor :: Int -> Sparsity.Sparsity -> DM
seedFor s sp =
  let n = Sparsity.nnz sp
      vs = [frac (sin (fromIntegral (s * 7919 + k * 104729 + 1) :: Double) * 43758.5453) | k <- [0 .. n - 1]]
      frac x = x - fromIntegral (floor x :: Int)
  in DM.newWith sp (if null vs then DM.newWith (0 :: Int) (1 :: Int) else col vs)

-- | One row of the checks() generators
data Chk = Chk
  { feature :: String
  , din :: Map String SX
  , dout :: Map String SX
  , solutionin :: Map String SX
  , solution :: Map String SX
  , point :: [(String, DM)]
  , ct0 :: Double
  , ctf :: Double
  }

-- | variations() of the python tests: an ode also as a dae
variations :: String -> Chk -> IO [Chk]
variations zname c
  | feature c /= "ode" = return [c]
  | otherwise = do
      let xs = Map.findWithDefault (error "x") "x" (din c)
      z <- SX.symMat zname (SX.size1 xs) (SX.size2 xs)
      let d = Map.insert "z" z (din c)
          o = Map.insert "alg" ((at (dout c) "ode" - z) * (-0.8)) (Map.insert "ode" z (dout c))
      return [c, c {feature = "dae", din = d, dout = o}]

solutionFunction :: Chk -> SX -> SX -> Function
solutionFunction c tstart tend =
  Function.fromDict "fs" (Map.union (Map.map subst (solution c)) (solutionin c)) C.integratorIn C.integratorOut
  where
    subst e = C.substitute e (C.vcat [tstart, tend] :: SX) (C.vcat [SX.new (ct0 c), SX.new (ctf c)] :: SX) :: SX

-- Shared fixture: q0 * exp(t^3/(3 p)) with cvodes
tendN, q0N, pN :: Double
tendN = 2.3
q0N = 7.1
pN = 2

data Fixture = Fixture {fIntegrator :: Function, fQe :: Function, fQ0 :: MX, fPar :: MX, fQend :: MX}

fixture :: IO Fixture
fixture = do
  t <- SX.sym "t"
  x <- SX.sym "x"
  p <- SX.sym "p"
  let dae = Map.fromList [("t", t), ("x", x), ("p", p), ("ode", x / p * t ** 2)]
      intg = C.integratorGridWith "integrator" "cvodes" dae 0 2.3 (opts [("reltol", val (1e-15 :: Double)), ("abstol", val (1e-15 :: Double)), ("fsens_err_con", val True)])
  q0 <- MX.sym "q0"
  par <- MX.sym "p"
  let qend = callM intg [("x0", q0), ("p", par)] `at` "xf"
  return (Fixture intg (Function.new "qe" [q0, par] [qend]) q0 par qend)

hessRef :: Double
hessRef =
  let te = tendN; q0 = q0N; p = pN
  in (q0 * te ** 6 * exp (te ** 3 / (3 * p))) / (9 * p ** 4) + (2 * q0 * te ** 3 * exp (te ** 3 / (3 * p))) / (3 * p ** 3)

b3 :: [[Double]]
b3 = [[1, 2.3, 4], [-2, 1.3, 4.7], [-2, 6, 9]]

-- | scipy.linalg.expm replacement: scaling and squaring with a Taylor series
expm :: [[Double]] -> [[Double]]
expm m =
  let n = length m
      norm = maximum [sum (map abs r) | r <- m]
      sq = max 0 (ceiling (logBase 2 norm) + 4 :: Int)
      sc = 2 ** negate (fromIntegral sq)
      x = map (map (* sc)) m
      eye = [[if i == j then 1 else 0 | j <- [0 .. n - 1]] | i <- [0 .. n - 1]]
      go (term, r) k = let t' = map (map (/ fromIntegral k)) (matmul term x) in (t', zipWith (zipWith (+)) r t')
      (_, r0) = foldl go (eye, eye) [1 .. 29 :: Int]
  in iterate (\a -> matmul a a) r0 !! sq
  where
    matmul a b = [[sum (zipWith (*) ra cb) | cb <- cols b] | ra <- a]
    cols b = foldr (zipWith (:)) (repeat []) b

-- | Height, velocity and integral of the height of the bouncing ball
exactBounce :: Double -> Double -> Double -> [Double]
exactBounce h0 p0 tt = go 0 0 h0 Nothing
  where
    g = 9.81
    go tb q h ub =
      let tau = maybe (sqrt (2 * h / g)) (\u -> 2 * u / g) ub
      in if tb + tau > tt
           then
             let tau2 = tt - tb
                 u0 = fromMaybe 0 ub
             in [h + u0 * tau2 - g * tau2 * tau2 / 2, u0 - g * tau2, q + h * tau2 + u0 * tau2 * tau2 / 2 - g * tau2 ** 3 / 6]
           else
             let q' = q + maybe (h * tau - g * tau ** 3 / 6) (\u -> u * tau * tau / 2 - g * tau ** 3 / 6) ub
                 v = maybe (-g * tau) (\u -> u - g * tau) ub
             in go (tb + tau) q' 0 (Just (-p0 * v))

dmOpts :: [(String, Double)] -> Opts
dmOpts kv = opts [(k, val v) | (k, v) <- kv]

-- ---------------------------------------------------------------- tests

tests :: [Test]
tests =
  [ test "Integration.full" $ do
      slow <- runSlow
      unless slow (skip "slow")
      t <- SX.sym "t"
      q <- SX.sym "q"
      p <- SX.sym "p"
      let dae = Map.fromList [("t", t), ("x", q), ("p", p), ("ode", q / p * t ** 2)]
          intg = C.integratorGridWith "integrator" "cvodes" dae 0 2.3 (dmOpts [("reltol", 1e-15), ("abstol", 1e-15)])
      assertThrows "No stats available" (Function.stats intg)
      let tf = 2.3
          sol = Function.fromDict "solution" (Map.fromList [("x0", q), ("p", p), ("xf", q * exp (SX.new (tf ** 3 :: Double) / (p * 3)))]) C.integratorIn C.integratorOut
      checkfun True True 6 "" intg sol (inputsOf intg [("x0", dmD 0.3), ("p", dmD 0.7)])
  , test "Integration.tools_trivial" $ do
      x <- SX.sym "x"
      p <- SX.symVec"p" 0
      tf <- SX.sym "tf"
      let f = Function.new "f" [x, p] [x]
      forM_ [C.simpleRK f, C.simpleIRK f, C.simpleIntegrator f] $ \intg -> do
        let sol = Function.named "solution" [x, p, tf] [x * exp tf] ["x0", "p", "h"] ["xf"]
        checkfun True True 3 "" intg sol (inputsOf intg [("x0", dmD 1), ("h", dmD 1)])
  , test "Integration.tools" $ do
      slow <- runSlow
      unless slow (skip "slow")
      t <- SX.sym "t"
      q <- SX.sym "q"
      p <- SX.sym "p"
      t0 <- SX.sym "t0"
      q0 <- SX.sym "q0"
      let f = Function.new "f" [C.vcat [q, t] :: SX, p] [C.vcat [q / p * t ** 2, 1] :: SX]
      forM_ [C.simpleRK2 f 500, C.simpleIRK2 f 50, C.simpleIntegrator f] $ \intg -> do
        let e = ((t0 + t) ** 3 - t0 ** 3) / (p * 3)
            sol = Function.fromDict "solver" (Map.fromList [("x0", C.vcat [q0, t0] :: SX), ("p", p), ("h", t), ("xf", C.vcat [q0 * exp e, t0 + t] :: SX)]) (Function.nameIn intg) (Function.nameOut intg)
        checkfun True True 3 "" intg sol (inputsOf intg [("x0", col [0.3, 0]), ("p", dmD 0.7), ("h", dmD 1)])
  , test "Integration.jac" $ do
      requireIntegrator "idas"
      requireIntegrator "cvodes"
      DM.setPrecision 18
      tstart <- SX.sym "tstart"
      tend <- SX.sym "tend"
      x <- SX.sym "x"
      t <- SX.sym "t"
      let intgs = [ Intg "idas" ["dae", "ode"] (with (dmOpts [("abstol", 1e-9), ("reltol", 1e-9)]) [("fsens_err_con", val True), ("calc_ic", val True), ("calc_icB", val True)])
                  , Intg "cvodes" ["ode"] (with (dmOpts [("abstol", 1e-5), ("reltol", 1e-5)]) [("fsens_err_con", val False), ("quad_err_con", val False)]) ]
          check = Chk "ode" (Map.fromList [("x", x), ("t", t)]) (Map.fromList [("ode", x)]) (Map.fromList [("x0", x)])
                    (Map.fromList [("xf", x * exp tend)]) [("x0", dmD 1)] 0 0.9995
      cs <- variations "x" check
      forM_ cs $ \c -> forM_ intgs $ \i -> when (feature c `elem` ifeatures i) $ do
        let dae = Map.union (din c) (dout c)
            fs = solutionFunction c tstart tend
        forM_ ["direct", "gmres", "bcgstab"] $ \scheme -> do
          let intg = C.integratorGridWith "integrator" (iname i) dae (ct0 c) (ctf c) (with (iopts i) [("newton_scheme", val scheme)])
              inp = [(k, d) | (k, d) <- point c, not (Sparsity.isEmpty (Function.sparsityIn fs k))]
          _ <- callD intg inp
          _ <- callD fs inp
          nstepsB <- statNum intg "nstepsB"
          nsteps <- statNum intg "nsteps"
          nlinsetups <- statNum intg "nlinsetups"
          nlinsetupsB <- statNum intg "nlinsetupsB"
          assertBool "nstepsB" (nstepsB < 2500)
          assertBool "nsteps" (nsteps < 1500)
          assertBool "nlinsetups" (nlinsetups < 100)
          assertBool "nlinsetupsB" (nlinsetupsB < 250)
      DM.setPrecision 6
  , test "Integration.lsolvers" $ do
      requireIntegrator "idas"
      requireIntegrator "cvodes"
      tstart <- SX.sym "tstart"
      tend <- SX.sym "tend"
      x <- SX.sym "x"
      p <- SX.sym "p"
      z <- SX.sym "z"
      let intgs = [ Intg "idas" ["dae", "ode"] (with (dmOpts [("abstol", 1e-9), ("reltol", 1e-9)]) [("fsens_err_con", val True), ("calc_ic", val True), ("calc_icB", val True)])
                  , Intg "cvodes" ["ode"] (with (dmOpts [("abstol", 1e-15), ("reltol", 1e-15)]) [("fsens_err_con", val True), ("quad_err_con", val False)]) ]
          c = Chk "dae" (Map.fromList [("x", x), ("z", z)]) (Map.fromList [("alg", x - z), ("ode", z)]) (Map.fromList [("x0", x), ("p", p)])
                (Map.fromList [("xf", x * exp (tend - tstart))]) [("x0", dmD 7.1), ("p", dmD 2)] 0.2 2.3
      forM_ intgs $ \i -> when (feature c `elem` ifeatures i) $ do
        let dae = Map.union (din c) (dout c)
            fs = solutionFunction c tstart tend
        forM_ ["direct", "gmres", "bcgstab"] $ \scheme -> do
          let msg = "f_options: newton_scheme " ++ scheme
              intg = C.integratorGridWith "integrator" (iname i) dae (ct0 c) (ctf c) (with (iopts i) [("newton_scheme", val scheme)])
              inputs = inputsOf intg [(k, d) | (k, d) <- point c, not (Sparsity.isEmpty (Function.sparsityIn intg k))]
          checkfun True False 4 msg intg fs inputs
          checkPure intg inputs
          checkSerialize intg inputs
  , test "Integration.X" $ do
      tstart <- SX.sym "tstart"
      tend <- SX.sym "tend"
      forM_ integrators $ \i -> do
        t <- SX.sym "t"
        x <- SX.sym "x"
        p <- SX.sym "p"
        let m = Map.fromList
            rowsC = [ ("ode", m [("x", x)], m [("ode", 0)], m [("xf", x)])
                    , ("ode", m [("x", x)], m [("ode", 1)], m [("xf", x + (tend - tstart))])
                    , ("ode", m [("x", x)], m [("ode", x)], m [("xf", x * exp (tend - tstart))])
                    , ("ode", m [("x", x), ("t", t)], m [("ode", t)], m [("xf", x + (tend ** 2 / 2 - tstart ** 2 / 2))])
                    , ("ode", m [("x", x), ("t", t)], m [("ode", x * t)], m [("xf", x * exp (tend ** 2 / 2 - tstart ** 2 / 2))])
                    , ("ode", m [("x", x), ("p", p)], m [("ode", x / p)], m [("xf", x * exp ((tend - tstart) / p))]) ]
            checks = [Chk f di do_ (m [("x0", x), ("p", p)]) so [("x0", dmD q0N), ("p", dmD pN)] 0.2 tendN | (f, di, do_, so) <- rowsC]
        forM_ checks $ \tt -> do
          cs <- variations "z" tt
          forM_ cs $ \c -> when (feature c `elem` ifeatures i) $ do
            let msg = iname i ++ ": " ++ show (Map.keys (din c)) ++ " => " ++ show (map SX.str (Map.elems (dout c)))
                dae = Map.union (din c) (dout c)
                fs = solutionFunction c tstart tend
                o0 = if iname i `elem` ["cvodes", "idas"] then with (iopts i) [("abstol", val (1e-9 :: Double)), ("reltol", val (1e-9 :: Double))] else iopts i
                o = if iname i == "idas"
                      then with o0 [ ("init_xdot", val (DM.nonzeros (fromMaybe (dmD 0) (lookup "x0" (point c)))))
                                   , ("calc_icB", val True)
                                   , ("augmented_options", val (opts [("init_xdot", C.VNone), ("abstol", val (1e-9 :: Double)), ("reltol", val (1e-9 :: Double))])) ]
                      else o0
                intg = C.integratorGridWith "integrator" (iname i) dae (ct0 c) (ctf c) o
                inputs = inputsOf intg [(k, d) | (k, d) <- point c, not (Sparsity.isEmpty (Function.sparsityIn intg k))]
            checkfun True False 4 msg intg fs inputs
            checkSerialize intg inputs
  , test "Integration.multipoint" $
      forM_ [i | i <- integrators, iname i `notElem` ["cvodes", "idas"]] $ \i -> do
        x <- MX.sym "x"
        p <- MX.sym "p"
        z <- MX.sym "z"
        u <- MX.sym "u"
        let dae = if "dae" `elem` ifeatures i
                    then Map.fromList [("x", x), ("z", z), ("p", p), ("u", u), ("ode", z + p * u), ("alg", z * cos z - x), ("quad", x ** 2)]
                    else Map.fromList [("x", x), ("p", p), ("u", u), ("ode", cos (x + p * u)), ("quad", x ** 2)]
            intA = C.integratorGridWith "integrator" (iname i) dae 0 0.1 (iopts i)
            intB = C.integratorGridWith "integrator" (iname i) dae 0.1 0.2 (iopts i)
            intI = C.integratorGridWith "integrator" (iname i) dae 0 [0.1, 0.2 :: Double] (iopts i)
            argTest = [("x0", dmD 0), ("p", dmD 0.15), ("u", rows [[1, 1.1]])]
            args = Function.convertIn intI (Function.mxIn intI) :: Map String MX
            [u1, u2] = C.horzsplitN (args `at` "u") 2 :: [MX]
            res1 = callM intA (Map.toList (Map.insert "u" u1 args))
            res2 = callM intB (Map.toList (Map.insert "x0" (res1 `at` "xf") (Map.insert "u" u2 args)))
            res = Map.union args (Map.fromList
                    [ ("qf", C.hcat [res1 `at` "qf", res1 `at` "qf" + res2 `at` "qf"] :: MX)
                    , ("xf", C.hcat [res1 `at` "xf", res2 `at` "xf"] :: MX)
                    , ("zf", C.hcat [res1 `at` "zf", res2 `at` "zf"] :: MX) ])
            fI = Function.fromDict "I" res (Function.nameIn intI) (Function.nameOut intI)
        _ <- callD fI argTest
        _ <- callD intI argTest
        checkfun True True 9 (iname i) intI fI (inputsOf intI argTest)
  , test "Integration.eval2" $ do
      fx <- fixture
      let qe = Function.new "qe" [fQ0 fx, fPar fx] [fQend fx ! 0]
          f = Function.new "f" [fQ0 fx] [C.apply1 qe [fQ0 fx, MX.new pN]]
      [o] <- callL f [dmD q0N]
      almost "Evaluation output mismatch" 9 (num o) (q0N * exp (tendN ** 3 / (3 * pN)))
  , test "Integration.issue92b" $ do
      t <- SX.sym "t"
      x <- SX.sym "x"
      y <- SX.sym "y"
      let dae = Map.fromList [("t", t), ("x", C.vcat [x, y] :: SX), ("ode", C.vcat [x, x * (1 + 1e-9)] :: SX)]
          intg = C.integratorWith "integrator" "cvodes" dae (opts [("fsens_err_con", val True)])
      _ <- callD intg [("x0", col [1, 0])]
      ok
  , test "Integration.issue92" $ do
      t <- SX.sym "t"
      x <- SX.sym "x"
      var <- MX.symVec"var" 2
      problem <- SX.sym "problem"
      let q = C.vcat [x, problem] :: SX
          dq = C.vcat [x, x] :: SX
          intg = C.integratorWith "integrator" "cvodes" (Map.fromList [("t", t), ("x", q), ("ode", dq)])
                   (opts [("fsens_err_con", val True), ("reltol", val (1e-12 :: Double))])
          qend = callM intg [("x0", var)] `at` "xf"
          f = Function.new "f" [var] [qend ! 0]
      (jout : _) <- callL (jacobianOld f 0 0) [col [1, 0]]
      almost "Evaluation output mismatch" 5 (num (jout !. (0, 0))) (exp 1)
  , test "Integration.eval" $ do
      fx <- fixture
      [o] <- callL (fQe fx) [dmD q0N, dmD pN]
      almost "Evaluation output mismatch" 9 (num o) (q0N * exp (tendN ** 3 / (3 * pN)))
  , test "Integration.jac1" $ do
      fx <- fixture
      (o : _) <- callL (jacobianOld (fQe fx) 0 0) [dmD q0N, dmD pN]
      almost "Evaluation output mismatch" 9 (num o) (exp (tendN ** 3 / (3 * pN)))
  , test "Integration.jac2" $ do
      fx <- fixture
      (o : _) <- callL (jacobianOld (fQe fx) 1 0) [dmD q0N, dmD pN]
      let te = tendN; q0 = q0N; p = pN
      almost "Evaluation output mismatch" 9 (num o) (-(q0 * te ** 3 * exp (te ** 3 / (3 * p))) / (3 * p * p))
  , test "Integration.bug_repeat" $ do
      let a = col [1, 0.1, 1]
          p0 = 1.13
          te = 0.4
      t <- SX.sym "t"
      q <- SX.symVec"y" 3
      p <- SX.sym "p"
      let dh = p + (q ! 0) ** 2
          o = with (dmOpts [("reltol", 1e-15), ("abstol", 1e-15)]) [("fsens_err_con", val True), ("steps_per_checkpoint", val (10000 :: Int))]
          jacAt ode = do
            q0 <- MX.symVec"q0" 3
            par <- MX.symVec"p" 1
            let intg = C.integratorGridWith "integrator" "cvodes" (Map.fromList [("x", q), ("p", p), ("t", t), ("ode", ode)]) 0 te o
                qend = callM intg [("x0", q0), ("p", par)] `at` "xf"
                qe = Function.new "qe" [q0, par] [qend]
            head <$> callL (jacobianOld qe 0 0) [a, dmD p0]
      outA <- jacAt (C.vcat [dh, q ! 0, dh] :: SX)
      outB <- jacAt (C.vcat [dh, q ! 0, dh * (1 + 1e-9)] :: SX)
      _ <- evaluate (outA - outB)
      ok
  , test "Integration.hess3" $ do
      fx <- fixture
      let intg = fIntegrator fx
          j = jacobianOld intg (Function.indexIn intg "p") (Function.indexOut intg "xf")
          h = jacobianOld j (Function.indexIn j "p") 0
      o <- callD h [("x0", dmD q0N), ("p", dmD pN)]
      almost "Evaluation output mismatch" 9 (num (o `at` "jac_jac_xf_p_p")) hessRef
  , test "Integration.hess4" $ do
      fx <- fixture
      let intg = fIntegrator fx
          j = jacobianOld intg (Function.indexIn intg "p") (Function.indexOut intg "xf")
      q0 <- MX.sym "q0"
      p <- MX.sym "p"
      let ji = Map.insert "q0" q0 (Map.insert "p" p (callM j [("x0", q0), ("p", p)]))
          jif = Function.fromDict "Ji" ji ["q0", "p"] (Function.nameOut j)
      (o : _) <- callL (jacobianOld jif 1 0) [dmD q0N, dmD pN]
      almost "Evaluation output mismatch" 9 (num o) hessRef
  , test "Integration.hess5" $ do
      fx <- fixture
      q0 <- MX.sym "q0"
      p <- MX.sym "p"
      let sol = callM (fIntegrator fx) [("x0", q0), ("p", p)]
          jt = Function.new "JT" [q0, p] [C.transpose (C.jacobian (sol `at` "xf") p :: MX) :: MX]
      (o : _) <- callL (jacobianOld jt 1 0) [dmD q0N, dmD pN]
      almost "Evaluation output mismatch" 9 (num o) hessRef
  , test "Integration.hess6" $ do
      fx <- fixture
      q0 <- MX.sym "q0"
      p <- MX.sym "p"
      let sol = Map.insert "q0" q0 (Map.insert "p" p (callM (fIntegrator fx) [("x0", q0), ("p", p)]))
          qe = Function.fromDict "qe" sol ["q0", "p"] C.integratorOut
      (o : _) <- callL (hessianOld qe 1 0) [dmD q0N, dmD pN]
      almost "Evaluation output mismatch" 7 (num o) hessRef
  , test "Integration.glibcbug" $ do
      let a = col [2.3, 4.3, 7.6]
          te = 0.7
      t <- SX.sym "t"
      q <- SX.symVec"q" 3
      p <- SX.symVec"p" 9
      let intg = C.integratorGridWith "integrator" "cvodes" (Map.fromList [("t", t), ("x", q), ("p", p), ("ode", C.mtimes (C.reshape p 3 3 :: SX) q :: SX)]) 0 te
                   (opts [("fsens_err_con", val True), ("steps_per_checkpoint", val (1000 :: Int))])
      q0 <- MX.symVec"q0" 3
      par <- MX.symVec"p" 9
      let qeJ = jacobianOld intg (Function.indexIn intg "p") (Function.indexOut intg "xf")
          qe = callM qeJ [("x0", q0), ("p", par)] `at` "jac_xf_p"
          qef = Function.new "qef" [q0, par] [qe]
      _ <- callL qef [a, col (concat b3)]
      ok
  , test "Integration.linear_system" $ do
      let a = col [2.3, 4.3, 7.6]
          te = 0.7
          be = rows (expm (map (map (* te)) b3))
      t <- SX.sym "t"
      q <- SX.symVec"q" 3
      p <- SX.symVec"p" 9
      let intg = C.integratorGridWith "integrator" "cvodes" (Map.fromList [("t", t), ("x", q), ("p", p), ("ode", C.mtimes (C.reshape p 3 3 :: SX) q :: SX)]) 0 te
                   (with (dmOpts [("reltol", 1e-15), ("abstol", 1e-15)]) [("fsens_err_con", val True), ("steps_per_checkpoint", val (10000 :: Int))])
      q0 <- MX.symVec"q0" 3
      par <- MX.symVec"p" 9
      let mxin = [("x0", q0), ("p", par)]
          qe = Function.new "qe" [q0, par] [callM intg mxin `at` "xf"]
          qendJ = callM (jacobianOld intg (Function.indexIn intg "x0") (Function.indexOut intg "xf")) mxin `at` "jac_xf_x0"
          qeJ = Function.new "qeJ" [q0, par] [qendJ]
          b = rows b3
      [qeOut] <- callL qe [a, C.vec b]
      chk 10 "jacobian('x0','xf')" (C.mtimes be a / 1e3) (qeOut / 1e3)
      [qeJOut] <- callL qeJ [a, C.vec b]
      chk 10 "jacobian('x0','xf')" (qeJOut / 1e3) (be / 1e3)
  , test "Integration.mathieu_system" $ do
      let a = col [0.3, 1.2]
          b = col [1.3, 4.3, 2.7]
          te = 0.7
      t <- SX.sym "t"
      q <- SX.symVec"q" 2
      p <- SX.symVec"p" 3
      let ode = C.vcat [q ! 1, (p ! 0 - p ! 1 * 2 * cos (p ! 2 * 2)) * q ! 0] :: SX
          intg = C.integratorGridWith "integrator" "cvodes" (Map.fromList [("x", q), ("p", p), ("t", t), ("ode", ode)]) 0 te
                   (with (dmOpts [("reltol", 1e-15), ("abstol", 1e-15)]) [("fsens_err_con", val True), ("steps_per_checkpoint", val (10000 :: Int))])
      q0 <- MX.symVec"q0" 2
      par <- MX.symVec"p" 3
      let qe = Function.new "qe" [q0, par] [callM intg [("x0", q0), ("p", par)] `at` "xf"]
      _ <- callL qe [a, b]
      ok
  , test "Integration.nl_system" $ do
      let a = col [1, 0.1]
          p0 = 1.13
          y0 = 1
          yc0 = 0.1
          dy0 = 0.1
          te = 0.4
      t <- SX.sym "t"
      q <- SX.symVec"y" 2
      p <- SX.symVec"p" 1
      let intg = C.integratorGridWith "integrator" "cvodes" (Map.fromList [("x", q), ("p", p), ("t", t), ("ode", C.vcat [q ! 1, p ! 0 + (q ! 1) ** 2] :: SX)]) 0 te
                   (with (dmOpts [("reltol", 1e-15), ("abstol", 1e-15)]) [("steps_per_checkpoint", val (10000 :: Int)), ("fsens_err_con", val True)])
      q0 <- MX.symVec"q0" 2
      par <- MX.symVec"p" 1
      let mxin = [("x0", q0), ("p", par)]
          qe = Function.new "qe" [q0, par] [callM intg mxin `at` "xf"]
          qeJx = Function.new "qeJ" [q0, par] [callM (jacobianOld intg (Function.indexIn intg "x0") (Function.indexOut intg "xf")) mxin `at` "jac_xf_x0"]
      [qeOut] <- callL qe [a, dmD p0]
      let sp = sqrt p0
          ta = tan (atan (yc0 / sp) + sp * te)
      almost "Nonlin ODE" 11 (num (qeOut ! 0)) ((2 * y0 - log (yc0 * yc0 / p0 + 1)) / 2 - log (cos (atan (yc0 / sp) + sp * te)))
      almost "Nonlin ODE" 11 (num (qeOut ! 1)) (sp * ta)
      [qeJOut] <- callL qeJx [a, dmD p0]
      let tb = tan (sp * te + atan (dy0 / sp))
          jr = rows [[1, (sp * tb - dy0) / (dy0 * dy0 + p0)], [0, (p0 * tb * tb + p0) / (dy0 * dy0 + p0)]]
      chk 10 "jacobian of Nonlin ODE" qeJOut jr
      (jf : _) <- callL (jacobianOld qe 0 0) [a, dmD p0]
      chk 10 "Jacobian of Nonlin ODE" jf jr
      let k = te * yc0 * yc0 - yc0 + p0 * te
          jr2 = col [ (sp * k * ta + yc0 * yc0) / (2 * p0 * yc0 * yc0 + 2 * p0 * p0)
                    , (sp * (k * ta * ta + te * yc0 * yc0 - yc0 + p0 * te) + (yc0 * yc0 + p0) * ta) / (sp * (2 * yc0 * yc0 + 2 * p0)) ]
      (jp : _) <- callL (jacobianOld qe 1 0) [a, dmD p0]
      chk 10 "Jacobian of Nonlin ODE" jp jr2
      let qeJ = Function.new "qeJ" [q0, par] [callM (jacobianOld intg (Function.indexIn intg "p") (Function.indexOut intg "xf")) mxin `at` "jac_xf_p"]
      [qp] <- callL qeJ [a, dmD p0]
      chk 10 "jacobian of Nonlin ODE" qp jr2
      checkThreadSafety qeJ [a, dmD p0]
      let qeJf = Function.new "qeJf" [q0, par] [C.vec (C.apply1 qeJ [q0, par]) :: MX]
      _ <- callL (jacobianOld qeJf 0 0) [a, dmD p0]
      ok
  , test "Integration.missing_symbols" $ do
      requireIntegrator "idas"
      x <- SX.sym "x"
      z <- SX.sym "z"
      p <- SX.sym "p"
      let dae = Map.fromList [("x", x), ("z", z), ("ode", z + p), ("alg", z * cos z - x)]
      assertThrows "[p] are free" (return $! Function.nIn (C.integrator "F" "idas" dae))
  , test "Integration.hessian2D" $ do
      let n = 2
          x0_ = col [1, 0.1]
          a_ = rows [[3, 1], [0.74, 4]]
      a <- SX.symMat"A" n n
      x <- SX.symVec"x" n
      let intg = C.integratorWith "I" "cvodes" (Map.fromList [("x", x), ("p", C.vec a :: SX), ("ode", C.mtimes a x :: SX)])
                   (opts [("fsens_err_con", val True), ("reltol", val (1e-12 :: Double))])
      _ <- callD intg [("x0", x0_), ("p", C.vec a_)]
      q0 <- MX.symVec"q0" n
      p <- MX.symVec"p" (n * n)
      let sol = callM intg [("x0", q0), ("p", p)]
          jt = Function.new "JT" [q0, p] [C.transpose (C.jacobian (sol `at` "xf") p :: MX) :: MX]
      _ <- callL (jacobianOld jt 1 0) [x0_, C.vec a_]
      ok
  , test "Integration.collocationPoints" $ do
      forM_ [(0, "radau"), (10, "radau"), (0, "legendre"), (10, "legendre"), (1, "foo")] $ \(k, s) ->
        assertThrows "" (return $! length (C.collocationPointsWith k s))
      forM_ [1 .. 9] $ \k -> do
        let r = C.collocationPointsWith k "radau"
        assertEqual "count" k (length r)
        almost "last" 10 (last r) 1
      forM_ [1 .. 9] $ \k -> assertEqual "count" k (length (C.collocationPointsWith k "legendre"))
  , test "Integration.thread_safety" $ do
      x <- MX.sym "x"
      let lin = col (linspace 0 10 40)
      forM_ integrators $ \i -> forM_ [4, 2] $ \threads -> do
        let intg = C.integratorWith "Integrator" (iname i) (Map.fromList [("x", x), ("ode", negate x)]) (iopts i)
            intgPar = Function.mapThreads intg 40 "thread" threads
        xf <- (`at` "xf") <$> callD intgPar [("x0", lin)]
        chk 5 (iname i) (C.normInf (C.transpose xf - lin * dmD (exp (-1)) :: DM)) (dmD 0)
  , test "Integration.simplify_zdim" $ do
      x <- MX.sym "x"
      let intg = C.integratorWith "intg" "rk" (Map.fromList [("x", x), ("ode", x ** 2)]) (opts [("simplify", val True)])
      assertEqual "nnz zf" 0 (Function.nnzOutWith intg "zf")
  , test "Integration.step_options_cvodes" $ do
      requireIntegrator "cvodes"
      x <- SX.sym "x"
      let intg = C.integratorGridWith "I" "cvodes" (Map.fromList [("x", x), ("ode", sin ((x * 10) ** 2))]) 0 0.5
                   (dmOpts [("step0", 1e-4), ("min_step_size", 1e-4), ("max_step_size", 1.1e-4)])
      _ <- callD intg [("x0", dmD 0)]
      n <- statNum intg "nsteps"
      assertBool "nsteps" (fromIntegral (truncate (0.5 / 1e-4 :: Double) :: Int) >= n && n >= fromIntegral (truncate (0.5 / 1.1e-4 :: Double) :: Int))
  , test "Integration.step_options_idas" $ do
      requireIntegrator "idas"
      x <- SX.sym "x"
      let intg = C.integratorGridWith "I" "cvodes" (Map.fromList [("x", x), ("ode", sin ((x * 10) ** 2))]) 0 0.5
                   (dmOpts [("step0", 1e-4), ("max_step_size", 1.1e-4)])
      _ <- callD intg [("x0", dmD 0)]
      n <- statNum intg "nsteps"
      assertBool "nsteps" (n >= fromIntegral (truncate (0.5 / 1.1e-4 :: Double) :: Int))
  , test "Integration.adjoint_without_parameters" $ do
      x <- MX.symVec"x" 3
      x0 <- MX.symVec"x0" 3
      let rates = col [1, 2, 3]
      forM_ [b | b <- ["cvodes", "idas"], C.hasIntegrator b] $ \backend ->
        forM_ [[1], [0.5, 1 :: Double]] $ \grid -> do
          let intg = C.integratorGridWith "I" backend (Map.fromList [("x", x), ("ode", negate (MX.new rates) * x)]) 0 grid
                       (with (dmOpts [("abstol", 1e-11), ("reltol", 1e-11)]) [("enable_forward", val False)])
              xf = callM intg [("x0", x0)] `at` "xf"
              j = Function.new "J" [x0] [C.jacobian (xf !. (range 0 2, -1)) x0 :: MX]
              ref = C.diag (exp (negate rates)) !. (range 0 2, all_) :: DM
          forM_ [[1, 2, 3], [3, 2, 1]] $ \value -> do
            [r] <- callL j [col value]
            chk 7 backend ref r
  , test "Integration.constraints_idas" $ do
      requireIntegrator "idas"
      x <- SX.sym "x"
      z <- SX.sym "z"
      p <- SX.sym "p"
      let dae = Map.fromList [("x", x), ("z", z), ("p", p), ("ode", z + p), ("alg", z * cos z - x)]
          i1 = C.integratorWith "I" "idas" dae (opts [("constraints", val [1, 1 :: Int])])
          i2 = C.integratorWith "I" "idas" dae (opts [("constraints", val [-1, -1 :: Int])])
      _ <- callD i1 [("x0", dmD 0), ("p", dmD 0.15)]
      assertThrows "IDA_CONSTR_FAIL" (callD i2 [("x0", dmD 0), ("p", dmD 0.15)])
  , test "Integration.constraints_idas_sensitivities" $ do
      requireIntegrator "idas"
      x <- MX.symVec"x" 2
      z <- MX.sym "z"
      p <- MX.symVec"p" 2
      let intg = C.integratorGridWith "I" "idas" (Map.fromList [("x", x), ("z", z), ("p", p), ("ode", negate p * x), ("alg", z + C.sum1 x)]) 0 1
                   (with (dmOpts [("abstol", 1e-11), ("reltol", 1e-11)]) [("constraints", val [2, 2, -2 :: Int]), ("enable_reverse", val False)])
          r = callM intg [("x0", MX.new [1, 2 :: Double]), ("z0", -3), ("p", p)]
          y = C.vcat [r `at` "xf", r `at` "zf"] :: MX
          j = Function.new "J" [p] [C.jacobian y p :: MX]
          e1 = exp (-1)
          e2 = exp (-2)
          ref = rows [[-e1, 0], [0, -2 * e2], [e1, 2 * e2]]
      [r1] <- callL j [col [1, 2]]
      chk 7 "J" ref r1
      [r2] <- callL (Function.deserialize (Function.serialize j)) [col [1, 2]]
      chk 7 "J serialized" ref r2
  , test "Integration.IDACalcIC_u" $ do
      requireIntegrator "idas"
      x <- MX.sym "x"
      u <- MX.sym "u"
      z <- MX.sym "z"
      let intg = C.integratorGrid "intg" "idas" (Map.fromList [("x", x), ("z", z), ("u", u), ("ode", z), ("alg", sqrt u - z)]) 0 1
      res <- callD intg [("x0", dmD 0), ("u", dmD 1)]
      almost "test_IDACalcIC_u" 5 (num (res `at` "xf")) 1
  , test "Integration.expand" $ do
      requireIntegrator "cvodes"
      forM_ [(True, "SXFunction"), (False, "MXFunction")] $ \(e, cls) -> do
        t <- MX.sym "t"
        q <- MX.sym "q"
        p <- MX.sym "p"
        let intg = C.integratorGridWith "integrator" "cvodes" (Map.fromList [("t", t), ("x", q), ("p", p), ("ode", q / p * t ** 2)]) 0 2.3 (opts [("expand", val e)])
        assertBool cls (Function.isA (Function.getFunctionWith intg "jacF") cls)
  , test "Integration.postpone_expand" $ do
      requireIntegrator "cvodes"
      x <- MX.sym "x"
      let j = Function.namedWith "jac_f" [x, MX.newWith 1 1] [negate x] ["x", "out_r"] ["jac_r_x"] (opts [("always_inline", val True)])
          f = Function.namedWith "f" [x] [x ** 2] ["x"] ["r"] (opts [("custom_jacobian", val j), ("jac_penalty", val (0 :: Int))])
          dae = Map.fromList [("x", x), ("ode", C.apply1 f [x - 2])]
          cases = [ (opts [("expand", val False)], "MXFunction", 1), (opts [("expand", val True)], "SXFunction", -2)
                  , (opts [("expand", val False), ("postpone_expand", val True)], "MXFunction", 1)
                  , (opts [("expand", val True), ("postpone_expand", val True)], "SXFunction", 1) ]
      forM_ cases $ \(o, cls, v) -> do
        let intg = C.integratorGridWith "integrator" "cvodes" dae 0 0.1 o
        _ <- callD intg [("x0", dmD 1)]
        let jf = Function.getFunctionWith intg "jacF"
        assertBool cls (Function.isA jf cls)
        r <- callD jf [("x", dmD 1)]
        chk 10 cls (r `at` "jac_ode_x") (dmD v)
  , test "Integration.idas_adjoint_zf_p" $ do
      requireIntegrator "idas"
      x <- MX.sym "x"
      z <- MX.sym "z"
      p <- MX.sym "p"
      u <- MX.sym "u"
      forM_ [z - p * x - u ** 2, z - p * x] $ \alg -> forM_ [negate x, negate x + u] $ \ode -> do
        let f = C.integratorGridWith "F" "idas" (Map.fromList [("x", x), ("z", z), ("p", p), ("u", u), ("ode", ode), ("alg", alg)]) 0 [1 :: Double]
                  (dmOpts [("abstol", 1e-12), ("reltol", 1e-12)])
        bigP <- MX.sym "P"
        bigU <- MX.symVec"U" 1
        let o = callM f [("x0", 2), ("z0", 0), ("p", bigP), ("u", bigU)]
            e = C.vcat [C.vec (o `at` "zf"), C.vec (o `at` "xf")] :: MX
            w = C.vcat [bigP, C.vec bigU] :: MX
            jac weight = Function.new "J" [w] [C.jacobianWith e w (opts [("helper_options", val (opts [("ad_weight", val (weight :: Int))]))]) :: MX]
            vv = col [0.5, 0.3]
        [a] <- callL (jac 0) [vv]
        [b] <- callL (jac 1) [vv]
        chk 6 "fwd vs rev" a b
  , test "Integration.reverse_grid_directions" $ do
      x <- SX.symVec"x" 2
      p <- SX.sym "p"
      let dae = Map.fromList [("x", x), ("p", p), ("ode", C.vcat [x ! 1, negate p * (x ! 0) ** 3] :: SX), ("quad", (x ! 0) ** 2)]
          cases = [ ("cvodes", dmOpts [("reltol", 1e-10), ("abstol", 1e-10)]), ("idas", dmOpts [("reltol", 1e-10), ("abstol", 1e-10)])
                  , ("rosenbrock", dmOpts [("step_size", 0.125)]), ("erk", with (dmOpts [("reltol", 1e-8), ("abstol", 1e-8)]) [("method", val "rk45")]) ]
      forM_ [(pl, o) | (pl, o) <- cases, C.hasIntegrator pl] $ \(plugin, o) -> do
        let f = C.integratorGridWith "F" plugin dae 0 [0.5, 1.0 :: Double] o
            inputs = [col [0.3, -0.2], DM.def, dmD 0.7, DM.newWith (1 :: Int) (0 :: Int)] ++ [DM.newWith (Function.sparsityIn f i) (dmD 0) | i <- [4 .. Function.nIn f - 1]]
        outputs <- callL f inputs
        let seeds = [[seedFor (10 * d + i) (Function.sparsityOut f i) | i <- [0 .. Function.nOut f - 1]] | d <- [0, 1]]
            both = [C.hcat [seeds !! 0 !! i, seeds !! 1 !! i] :: DM | i <- [0 .. Function.nOut f - 1]]
        adj2 <- callL (Function.reverse f 2) (inputs ++ outputs ++ both)
        forM_ [0, 1] $ \d -> do
          adj1 <- callL (Function.reverse f 1) (inputs ++ outputs ++ seeds !! d)
          forM_ [0 .. Function.nIn f - 1] $ \i -> unless (Function.nnzInWith f i == 0) $
            chk 8 plugin (adj1 !! i) ((C.horzsplitN (adj2 !! i) 2 :: [DM]) !! d)
  , test "Integration.events_sparsity" $ do
      let g = 9.81
      x <- SX.symVec"x" 2
      p <- SX.sym "p"
      tr <- bounceTransition 0
      let dae = Map.fromList [("x", x), ("p", p), ("ode", C.vcat [x ! 1, SX.new (negate g)] :: SX), ("zero", x ! 0)]
          grid = linspace 0.1 4 40
          cases = [("rk", opts [("number_of_finite_elements", val (100 :: Int))]), ("cvodes", dmOpts [("abstol", 1e-12), ("reltol", 1e-12)])]
      forM_ [(pl, o) | (pl, o) <- cases, C.hasIntegrator pl] $ \(plugin, o) -> do
        let f = C.integratorGridWith "F" plugin dae 0 grid (with o [("transition", val tr), ("event_tol", val (1e-12 :: Double)), ("max_event_iter", val (20 :: Int))])
        v <- MX.symVec"v" 3
        let xf = (callM f [("x0", v !. (range 0 2, 0)), ("p", v ! 2)] `at` "xf") !. (all_, -1)
            gF = Function.new "G" [v] [xf, C.jacobian xf v :: MX]
        assertBool "dense" (Sparsity.isDense (Function.sparsityOut gF 1))
        let v0 = col [2, 0.3, 0.8]
        [_, jg] <- callL gF [v0]
        fd <- fdJacobian gF v0 1e-6
        chk 5 plugin jg fd
  , test "Integration.events_idas" $ do
      requireIntegrator "idas"
      let g = 9.81
          grid = linspace 0.1 1.5 15
          tb = sqrt (4 / g)
          ub = 0.8 * g * tb
          hv = rows [ [if tt < tb then 2 - g * tt * tt / 2 else ub * (tt - tb) - g * (tt - tb) ** 2 / 2 | tt <- grid]
                    , [if tt < tb then -g * tt else ub - g * (tt - tb) | tt <- grid] ]
      x <- SX.symVec"x" 2
      z <- SX.sym "z"
      p <- SX.sym "p"
      t0 <- bounceTransition 0
      t1 <- bounceTransition 1
      let ode = Map.fromList [("x", x), ("p", p), ("ode", C.vcat [x ! 1, SX.new (negate g)] :: SX), ("zero", x ! 0)]
          dae = Map.fromList [("x", x), ("z", z), ("p", p), ("ode", C.vcat [z, SX.new (negate g)] :: SX), ("alg", z - x ! 1), ("zero", x ! 0)]
      forM_ [(ode, t0), (dae, t1)] $ \(sys, tr) -> do
        let f = C.integratorGridWith "F" "idas" sys 0 grid (with (dmOpts [("abstol", 1e-12), ("reltol", 1e-12), ("event_tol", 1e-12)]) [("transition", val tr), ("max_event_iter", val (20 :: Int))])
        r <- callD f [("x0", col [2, 0]), ("z0", dmD 0), ("p", dmD 0.8)]
        chk 7 "xf" (r `at` "xf") hv
  , test "Integration.runtime_integrator_quadrature_error_control" $ do
      t <- SX.sym "t"
      x <- SX.sym "x"
      let dae = Map.fromList [("t", t), ("x", x), ("ode", 0 * x), ("quad", exp (t * 10))]
          exact = (exp 10 - 1) / 10
          o = dmOpts [("abstol", 1e-9), ("reltol", 1e-9), ("step0", 1.0)]
      forM_ [pl | pl <- ["erk", "rosenbrock"], C.hasIntegrator pl] $ \plugin -> do
        let def = C.integratorGridWith "default" plugin dae 0 1 o
            enabled = C.integratorGridWith "enabled" plugin dae 0 1 (with o [("quad_err_con", val True)])
            disabled = C.integratorGridWith "disabled" plugin dae 0 1 (with o [("quad_err_con", val False)])
            qf f = num . (`at` "qf") <$> callD f [("x0", dmD 0)]
        qd <- qf def
        qe <- qf enabled
        qn <- qf disabled
        assertEqual "default = enabled" qd qe
        assertBool "accurate" (abs (qd - exact) < 1e-4)
        assertBool "inaccurate" (abs (qn - exact) > 1e-2)
        nd <- statNum def "n_steps"
        nn <- statNum disabled "n_steps"
        assertBool "more steps" (nd > nn)
  , test "Integration.rosenbrock_order" $ do
      requireIntegrator "idas"
      t <- SX.sym "t"
      x <- SX.symVec"x" 2
      z <- SX.sym "z"
      let dae = Map.fromList [ ("t", t), ("x", x), ("z", z), ("ode", C.vcat [negate z + x ! 1 * 0.5, negate (x ! 0) * z + sin t] :: SX)
                             , ("alg", z ** 3 + z - (x ! 0) ** 2 * (1 + cos t * 0.5)), ("quad", z * x ! 1) ]
          a = [("x0", col [1, 0.5]), ("z0", dmD 0.6)]
      ref <- callD (C.integratorGridWith "ref" "idas" dae 0 2 (dmOpts [("reltol", 1e-14), ("abstol", 1e-14)])) a
      errs <- forM [8, 16, 32 :: Int] $ \n -> do
        r <- callD (C.integratorGridWith "F" "rosenbrock" dae 0 2 (dmOpts [("step_size", 2 / fromIntegral n)])) a
        return (maximum [num (C.normInf (r `at` k - ref `at` k) :: DM) | k <- ["xf", "zf", "qf"]])
      forM_ (zip errs (tail errs)) $ \(e1, e2) -> assertBool "order" (logBase 2 (e1 / e2) > 4.6)
  , test "Integration.rosenbrock_ind" $ do
      t <- SX.sym "t"
      x <- SX.symVec"x" 2
      z <- SX.sym "z"
      p <- SX.symVec"p" 2
      u <- SX.sym "u"
      let dae = Map.fromList [ ("t", t), ("x", x), ("z", z), ("p", p), ("u", u)
                             , ("ode", C.vcat [negate z + p ! 0 * x ! 1 + u, negate (x ! 0) * z + p ! 1 * sin t] :: SX)
                             , ("alg", z ** 3 + z - (x ! 0) ** 2 * (1 + cos t * 0.5)), ("quad", z * x ! 1 + p ! 1 * (x ! 0) ** 2) ]
      forM_ [dmOpts [("step_size", 0.1)], dmOpts [("reltol", 1e-6), ("abstol", 1e-6)]] $ \o ->
        forM_ [[0.5, 1, 2], [0, 1, 2 :: Double]] $ \grid -> do
          let f = C.integratorGridWith "F" "rosenbrock" dae 0 grid o
          v <- MX.symVec"v" 7
          let r = callM f [("x0", v !. (range 0 2, 0)), ("z0", 0.5), ("p", v !. (range 2 4, 0)), ("u", C.transpose (v !. (range 4 7, 0)) :: MX)]
              o2 = C.vcat [C.vec (r `at` "xf"), C.vec (r `at` "zf"), C.vec (r `at` "qf")] :: MX
              v0 = col [1, 0.5, 0.5, 0.3, 0.1, -0.2, 0.3]
          checkJacobian o2 v v0 12
          h <- checkHessian (C.sumsqr o2) v v0 12
          chk 12 "Hessian symmetry" h (C.transpose h)
  , test "Integration.erk" $ do
      t <- SX.sym "t"
      x <- SX.symVec"x" 2
      p <- SX.sym "p"
      u <- SX.sym "u"
      let dae = Map.fromList [("t", t), ("x", x), ("p", p), ("u", u), ("ode", C.vcat [x ! 1, negate p * x ! 0 + u * cos t] :: SX), ("quad", (x ! 0) ** 2)]
          w = 1.3
          exact tt = col [cos (w * tt), -w * sin (w * tt)]
      errs <- forM [0.1, 0.05, 0.025] $ \h -> do
        r0 <- callD (C.integratorGridWith "F" "erk" dae 0 [0.37, 2.0 :: Double] (with (dmOpts [("step_size", h)]) [("method", val "rk4")])) [("x0", col [1, 0]), ("p", dmD (w * w))]
        let xf = r0 `at` "xf"
        return (num (C.normInf (xf !. (all_, 1) - exact 2.0) :: DM), num (C.normInf (xf !. (all_, 0) - exact 0.37) :: DM))
      forM_ (zip errs (tail errs)) $ \((a1, b1), (a2, b2)) -> do
        assertBool "order end" (logBase 2 (a1 / a2) > 3.8)
        assertBool "order dense" (logBase 2 (b1 / b2) > 3.4)
      let args = [("x0", col [1, 0.2]), ("p", dmD 2), ("u", rows [[0.3, -0.1]])]
      r <- callD (C.integratorGridWith "F" "erk" dae 0 [0.5, 1.0 :: Double] (with (dmOpts [("step_size", 0.1)]) [("method", val "rk4")])) args
      ref <- callD (C.integratorGridWith "F" "rk" dae 0 [0.5, 1.0 :: Double] (opts [("number_of_finite_elements", val (10 :: Int))])) args
      forM_ ["xf", "qf"] $ \k -> chk 14 k (ref `at` k) (r `at` k)
      forM_ [10, 1000] $ \n -> do
        let f = C.integratorGridWith "F" "erk" dae 0 (linspace 0 10 n) (with (dmOpts [("step_size", 0.05)]) [("control_group_size", val [n])])
        _ <- callD f [("x0", col [1, 0]), ("p", dmD (w * w))]
        s <- statNum f "n_steps"
        assertEqual "n_steps" 200 s
  , test "Integration.erk_derivatives" $ do
      t <- SX.sym "t"
      x <- SX.symVec"x" 2
      p <- SX.sym "p"
      u <- SX.sym "u"
      let dae = Map.fromList [("t", t), ("x", x), ("p", p), ("u", u), ("ode", C.vcat [x ! 1, negate p * (x ! 0) ** 3 + u * cos t] :: SX), ("quad", (x ! 0) ** 2 + u * x ! 1)]
          grid = [0, 0.13, 0.31, 0.37, 1.0, 1.15, 2.0]
      forM_ [replicate 7 0.1, [0.1, 0.1, 0.1, 0.3, 0.3, 0.3, 0.3], linspace 0.1 0.4 7] $ \u0 -> do
        let f = C.integratorGridWith "F" "erk" dae 0 grid (dmOpts [("step_size", 0.1)])
        v <- MX.symVec"v" 10
        let r = callM f [("x0", v !. (range 0 2, 0)), ("p", v ! 2), ("u", C.transpose (v !. (range 3 10, 0)) :: MX)]
            o = C.vcat [C.vec (r `at` "xf"), C.vec (r `at` "qf")] :: MX
            v0 = col ([1, 0.5, 1.7] ++ u0)
            obj = C.sumsqr o :: MX
        checkJacobian o v v0 13
        _ <- checkHessian obj v v0 12
        [g] <- callL (Function.new "g" [v] [C.gradient obj v :: MX]) [v0]
        fd <- fdJacobian (Function.new "f" [v] [obj]) v0 1e-6
        chk 7 "FD" g (C.transpose fd)
  , test "Integration.control_groups" $ do
      t <- SX.sym "t"
      x <- SX.symVec"x" 2
      z <- SX.sym "z"
      p <- SX.sym "p"
      u <- SX.sym "u"
      let ode = Map.fromList [("t", t), ("x", x), ("p", p), ("u", u), ("ode", C.vcat [x ! 1, negate p * (x ! 0) ** 3 + u * cos t] :: SX), ("quad", (x ! 0) ** 2 + u * x ! 1)]
          dae = Map.fromList [("t", t), ("x", x), ("z", z), ("p", p), ("u", u), ("ode", C.vcat [x ! 1, negate p * x ! 0 + u * z] :: SX), ("alg", z ** 3 + z - u - x ! 0 * 0.5), ("quad", (x ! 0) ** 2 + u * z)]
          grid = [0.2, 0.3, 0.5, 1.0, 1.2, 2.0]
          cases = [ ("erk", with (dmOpts [("step_size", 0.1)]) [("method", val "rk4")]), ("rosenbrock", dmOpts [("step_size", 0.1)])
                  , ("erk", with (dmOpts [("reltol", 1e-10), ("abstol", 1e-10)]) [("max_tape_steps", val (500 :: Int))])
                  , ("rosenbrock", with (dmOpts [("reltol", 1e-10), ("abstol", 1e-10)]) [("max_tape_steps", val (500 :: Int))]) ]
      forM_ cases $ \(plugin, o) -> do
        let d = if plugin == "rosenbrock" then dae else ode
        r <- callD (C.integratorGridWith "F" plugin d 0 grid o) [("u", rows [[0.1, 0.1, 0.3, 0.2, 0.2, 0.2]]), ("x0", col [1, 0.5]), ("p", dmD 1.7)]
        rg <- callD (C.integratorGridWith "F" plugin d 0 grid (with o [("control_group_size", val [2, 1, 3 :: Int])])) [("u", rows [[0.1, 0.3, 0.2]]), ("x0", col [1, 0.5]), ("p", dmD 1.7)]
        forM_ ["xf", "zf", "qf"] $ \k -> chk 6 k (r `at` k) (rg `at` k)
        forM_ [Nothing, Just [2, 1, 3]] $ \cgs -> do
          let groups = fromMaybe (replicate 6 1) cgs
              f = C.integratorGridWith "F" plugin d 0 grid (with o [("control_group_size", val (groups :: [Int]))])
              n = 3 + Function.size2In f (3 :: Int)
          v <- MX.symVec"v" n
          let rv = callM f [("x0", v !. (range 0 2, 0)), ("p", v ! 2), ("u", C.transpose (v !. (range 3 n, 0)) :: MX)]
              outv = C.vcat [C.vec (rv `at` "xf"), C.vec (rv `at` "zf"), C.vec (rv `at` "qf")] :: MX
              gF = Function.new "G" [v] [outv, C.jtimes outv v (MX.eye n) :: MX, C.transpose (C.jtimes4 outv v (MX.eye (MX.numel outv)) True :: MX) :: MX]
              v0 = col ([1, 0.5, 1.7] ++ replicate (n - 3) 0.2)
          go <- callL gF [v0]
          jfd <- fdJacobian gF v0 1e-6
          chk 7 "fwd vs FD" jfd (go !! 1)
          chk 7 "adj vs FD" jfd (go !! 2)
          let start = scanl (+) 0 groups
          forM_ [0, 1 :: Int] $ \wgt -> do
            let jsp = Function.jacSparsityBlockWith (Function.newWith "J" [v] [outv] (opts [("ad_weight_sp", val wgt)])) 0 0 True
                dep = fullDM (DM.newWith jsp (dmD 1))
            forM_ [0 .. 5] $ \k -> forM_ [0 .. n - 4] $ \j -> do
              let anyDep = dep !! (2 * k) !! (3 + j) /= 0 || dep !! (2 * k + 1) !! (3 + j) /= 0
              assertEqual ("dependency " ++ show (k, j)) (start !! j <= k) anyDep
      assertThrows "must sum to the number of output times" (return $! Function.nIn (C.integratorGridWith "F" "erk" ode 0 grid (opts [("control_group_size", val [2, 1 :: Int])])))
  , test "Integration.erk_rk45" $ do
      requireIntegrator "cvodes"
      t <- SX.sym "t"
      x <- SX.symVec"x" 2
      p <- SX.sym "p"
      let dae = Map.fromList [("t", t), ("x", x), ("p", p), ("ode", C.vcat [x ! 1, negate p * x ! 0] :: SX), ("quad", (x ! 0) ** 2)]
          w = 1.3
          exact tt = [cos (w * tt), -w * sin (w * tt)]
      errs <- forM [0.1, 0.05, 0.025] $ \h -> do
        r <- callD (C.integratorGridWith "F" "erk" dae 0 2 (with (dmOpts [("step_size", h)]) [("method", val "rk45")])) [("x0", col [1, 0]), ("p", dmD (w * w))]
        return (maximum (zipWith (\a b -> abs (a - b)) (DM.nonzeros (r `at` "xf")) (exact 2.0)))
      forM_ (zip errs (tail errs)) $ \(e1, e2) -> assertBool "order" (logBase 2 (e1 / e2) > 4.7)
      let grid = linspace 0.1 10 50
      forM_ [1e-6, 1e-9] $ \tol -> do
        let f = C.integratorGridWith "F" "erk" dae 0 grid (with (dmOpts [("reltol", tol), ("abstol", tol)]) [("method", val "rk45")])
        r <- callD f [("x0", col [1, 0]), ("p", dmD (w * w))]
        let xf = fullDM (r `at` "xf")
            e = maximum [abs (xf !! i !! j - exact (grid !! j) !! i) | j <- [0 .. 49], i <- [0, 1]]
        assertBool "error bound" (e < 10 * tol)
        assertBool "error not too small" (e > 0.01 * tol)
        ns <- statNum f "n_steps"
        nr <- statNum f "n_reject"
        nh <- statNum f "n_rhs"
        assertEqual "n_rhs" (1 + 6 * (ns + nr)) nh
      let dae2 = Map.fromList [("x", x), ("ode", C.vcat [-50 * (x ! 0 - cos (x ! 1)), 1] :: SX)]
          f2 = C.integratorGridWith "F" "erk" dae2 0 1 (with (dmOpts [("step0", 0.5)]) [("method", val "rk45")])
      r <- callD f2 [("x0", col [0, 0])]
      ref <- callD (C.integratorGridWith "F" "cvodes" dae2 0 1 (dmOpts [("reltol", 1e-12), ("abstol", 1e-12)])) [("x0", col [0, 0])]
      chk 5 "rejections" (ref `at` "xf") (r `at` "xf")
      nrej <- statNum f2 "n_reject"
      assertBool "rejected" (nrej > 0)
      assertThrows "unknown method" (return $! Function.nIn (C.integratorGridWith "F" "erk" dae 0 1 (opts [("method", val "rk5")])))
  , test "Integration.erk_rk45_derivatives" $ do
      t <- SX.sym "t"
      x <- SX.symVec"x" 2
      p <- SX.sym "p"
      u <- SX.sym "u"
      let dae = Map.fromList [("t", t), ("x", x), ("p", p), ("u", u), ("ode", C.vcat [x ! 1, negate p * (x ! 0) ** 3 + u * cos t] :: SX), ("quad", (x ! 0) ** 2 + u * x ! 1)]
          grid = [0, 0.13, 0.31, 0.37, 1.0, 1.15, 2.0]
      forM_ [replicate 7 0.1, [0.1, 0.1, 0.1, 0.3, 0.3, 0.3, 0.3]] $ \u0 -> do
        let f = C.integratorGridWith "F" "erk" dae 0 grid (with (dmOpts [("reltol", 1e-5), ("abstol", 1e-5)]) [("method", val "rk45")])
        v <- MX.symVec"v" 10
        let r = callM f [("x0", v !. (range 0 2, 0)), ("p", v ! 2), ("u", C.transpose (v !. (range 3 10, 0)) :: MX)]
            o = C.vcat [C.vec (r `at` "xf"), C.vec (r `at` "qf")] :: MX
            v0 = col ([1, 0.5, 1.7] ++ u0)
        checkJacobian o v v0 13
        _ <- checkHessian (C.sumsqr o) v v0 11
        ok
  , test "Integration.events_bouncing_ball" $ do
      x <- SX.symVec"x" 2
      p <- SX.sym "p"
      tr <- bounceTransition 0
      let dae = Map.fromList [("x", x), ("p", p), ("ode", C.vcat [x ! 1, SX.new (-9.81 :: Double)] :: SX), ("quad", x ! 0), ("zero", x ! 0)]
          grid = linspace 0.1 4 40
          h0 = 2.0
          p0 = 0.8
          ex = [exactBounce h0 p0 tt | tt <- grid]
          xfRef = rows [map (!! 0) ex, map (!! 1) ex]
          qfRef = rows [map (!! 2) ex]
      forM_ [e | e <- eventIntegrators, events e] $ \e -> do
        let f = C.integratorGridWith "F" (ename e) dae 0 grid (with (eopts e) [("transition", val tr), ("event_tol", val (1e-12 :: Double))])
        r <- callD f [("x0", col [h0, 0]), ("p", dmD p0)]
        chk (edigits e) (ename e) (r `at` "xf") xfRef
        chk (edigits e) (ename e) (r `at` "qf") qfRef
        he <- hasStat f "n_events"
        when he $ statNum f "n_events" >>= assertEqual "n_events" 5
        v <- MX.symVec"v" 3
        let rv = callM f [("x0", v !. (range 0 2, 0)), ("p", v ! 2)]
            o = C.vcat [(rv `at` "xf") !. (all_, -1), (rv `at` "qf") ! (-1)] :: MX
            gF = Function.new "G" [v] [o, C.jacobian o v :: MX]
            v0 = col [h0, 0.3, p0]
        [_, jg] <- callL gF [v0]
        fd <- fdJacobian gF v0 1e-6
        chk (min 6 (edigits e)) (ename e) jg fd
  , test "Integration.events_dae" $ do
      let g = 9.81
      x <- SX.symVec"x" 2
      z <- SX.sym "z"
      p <- SX.sym "p"
      tr1 <- bounceTransition 1
      tr0 <- bounceTransition 0
      let dae = Map.fromList [("x", x), ("z", z), ("p", p), ("ode", C.vcat [z, SX.new (negate g)] :: SX), ("alg", z - x ! 1), ("zero", x ! 0)]
          grid = linspace 0.1 3 30
          refF = C.integratorGridWith "ref" "erk" (Map.fromList [("x", x), ("p", p), ("ode", C.vcat [x ! 1, SX.new (negate g)] :: SX), ("zero", x ! 0)]) 0 grid
                   (with (dmOpts [("event_tol", 1e-12), ("abstol", 1e-11), ("reltol", 1e-11)]) [("transition", val tr0)])
          v0 = col [2, 0.3, 0.8]
      xfRef <- (`at` "xf") <$> callD refF [("x0", v0 !. (range 0 2, 0)), ("p", v0 ! 2)]
      forM_ [e | e <- eventIntegrators, eventsDae e] $ \e -> do
        let f = C.integratorGridWith "F" (ename e) dae 0 grid (with (eopts e) [("transition", val tr1), ("event_tol", val (1e-12 :: Double))])
        v <- MX.symVec"v" 3
        let r = callM f [("x0", v !. (range 0 2, 0)), ("z0", v ! 1), ("p", v ! 2)]
            o = C.vcat [C.vec (r `at` "xf"), C.vec (r `at` "zf")] :: MX
            gF = Function.new "G" [v] [o, C.jacobian o v :: MX]
        [go, jg] <- callL gF [v0]
        chk (edigits e) (ename e) go (C.vcat [C.vec xfRef, C.transpose (xfRef !. (1, all_))] :: DM)
        fd <- fdJacobian gF v0 1e-6
        chk (min 6 (edigits e)) (ename e) jg fd
  , test "Integration.events_breaking_spring" $ do
      x <- SX.symVec"x" 3
      p <- SX.symVec"p" 3
      u <- SX.sym "u"
      index <- SX.sym "index"
      t <- SX.sym "t"
      let f = C.ifElse (x ! 2 .< 0.5) (negate (p ! 1) * x ! 1 + u) (0 :: SX) :: SX
          dae = Map.fromList [("x", x), ("p", p), ("u", u), ("ode", C.vcat [(f - p ! 2 * x ! 0) / p ! 0, x ! 0, 0] :: SX), ("zero", 2 - x ! 1)]
          tr = Function.named "transition" [index, t, x, SX.newWith 0 1, p, u] [C.vcat [x ! 0, x ! 1, 1] :: SX, SX.newWith 0 1] transitionIn transitionOut
          grid = linspace 0.04 4 100
          d = [if i >= 20 && i < 30 then -5 else if i >= 40 && i < 50 then 15 else 0 | i <- [0 .. 99 :: Int]]
          x0 = col [-5, -1, 0]
          p0 = col [1, 2, 0.1]
          dd = col d
      v <- MX.symVec"v" 3
      let outputs fn =
            let xf = callM fn [("x0", MX.new x0), ("p", v), ("u", MX.new dd)] `at` "xf"
            in Function.new "G" [v] [xf, C.jacobian xf v :: MX]
      ref <- callL (outputs (C.integratorGridWith "ref" "erk" dae 0 grid (with (dmOpts [("event_tol", 1e-12), ("abstol", 1e-12), ("reltol", 1e-12)]) [("transition", val tr)]))) [p0]
      let call0 = [("x0", x0), ("p", p0), ("u", dd)]
      forM_ [e | e <- eventIntegrators, events e] $ \e -> do
        let fI = C.integratorGridWith "F" (ename e) dae 0 grid (with (eopts e) [("transition", val tr), ("event_tol", val (1e-12 :: Double))])
        r <- callL (outputs fI) [p0]
        chk (edigits e - 1) (ename e) (r !! 0) (ref !! 0)
        chk (edigits e - 2) (ename e) (r !! 1) (ref !! 1)
        _ <- callD fI call0
        he <- hasStat fI "n_events"
        when he $ statNum fI "n_events" >>= assertEqual "n_events" 1
      let f0 = C.integratorGridWith "F" "erk" dae 0 grid (opts [("transition", val tr), ("max_events", val (0 :: Int))])
      assertThrows "max_events" (callD f0 call0)
  , test "Integration.erk_tape" $ do
      x <- SX.symVec"x" 2
      let dae = Map.fromList [("x", x), ("ode", C.vcat [x ! 1, negate (x ! 0)] :: SX)]
      forM_ [0, 3, 1000 :: Int] $ \nTape -> do
        let f = C.integratorGridWith "F" "erk" dae 0 10 (opts [("method", val "rk45"), ("max_tape_steps", val nTape)])
        x0 <- MX.symVec"x0" 2
        let g = Function.new "G" [x0] [C.jtimes4 (C.sumsqr (callM f [("x0", x0)] `at` "xf") :: MX) x0 (MX.onesWith 1 1) True :: MX]
        if nTape == 3
          then assertThrows "increase max_tape_steps" (callL g [col [1, 0.5]])
          else do
            [r] <- callL g [col [1, 0.5]]
            chk 5 "adjoint" r (col [2, 1])
        when (nTape == 0) $ do
          cg <- CodeGenerator.new "tape_cg.c"
          assertThrows "need max_tape_steps for code generation" (CodeGenerator.add cg g)
  ]
