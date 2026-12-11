-- | Port of test/dotnet/ADTest.cs (test/python/ad.py)
module ADTest (tests) where

import CasadiTest
import qualified Casadi as C
import qualified Casadi.DM as DM
import qualified Casadi.SX as SX
import qualified Casadi.MX as MX
import qualified Casadi.Function as Function
import qualified Casadi.Sparsity as Sparsity
import Casadi (DM, SX, MX, Sparsity, Value, (!), (!.), all_, ix, list)
import Control.Exception (evaluate)
import Control.Monad (forM, forM_, unless, when)
import Data.IORef
import qualified Data.Map.Strict as Map

shapes, types :: [String]
shapes = ["column", "row", "matrix"]
types = ["dense", "sparse"]

combos :: [(String, String, String, String)]
combos = [(is, os, it, ot) | is <- shapes, os <- shapes, it <- types, ot <- types]

key :: String -> String -> String
key shape typ = shape ++ " " ++ typ

data Fixture = Fixture
  { sxin :: Map.Map String SX
  , sxout :: Map.Map String SX
  , mxin :: Map.Map String MX
  , mxout :: Map.Map String (MX -> MX)
  }

nzM :: MX -> Int -> MX
nzM x k = MX.getNz x (ix k)

outList :: MX -> [MX]
outList xyz =
  [ nzM xyz 0
  , nzM xyz 0 + 2 * nzM xyz 1 ** 2
  , nzM xyz 0 + 2 * nzM xyz 1 ** 3 + 3 * nzM xyz 2 ** 4
  , nzM xyz 3
  ]

-- | The outputs at rows (or columns) 0, 2, 4, 5 of a 6x1 (or 1x6) matrix
temp1, temp2 :: MX -> MX
temp1 xyz = C.modify (MX.newWith (6 :: Int) (1 :: Int)) $ \m ->
  mapM_ (\(i, e) -> C.writeAt2 m i 0 e) (zip [0, 2, 4, 5] (outList xyz))
temp2 xyz = C.modify (MX.newWith (1 :: Int) (6 :: Int)) $ \m ->
  mapM_ (\(j, e) -> C.writeAt2 m 0 j e) (zip [0, 2, 4, 5] (outList xyz))

fixture :: IO Fixture
fixture = do
  x <- SX.sym "x"
  y <- SX.sym "y"
  z <- SX.sym "z"
  w <- SX.sym "w"
  let o = [x, x + 2 * y ** 2, x + 2 * y ** 3 + 3 * z ** 4, w]
      sparse6 es = C.modify (SX.newWith (6 :: Int) (1 :: Int)) $ \m ->
        mapM_ (\(i, e) -> C.writeAt2 m i 0 e) (zip [0, 2, 4, 5] es)
      outp = sparse6 o
      inp = sparse6 [x, y, z, w]
      sp = Sparsity.t (Sparsity.fromCcs 1 6 [0, 1, 1, 2, 2, 3, 4] [0, 0, 0, 0])
      spT = Sparsity.t (Sparsity.fromCcs 6 1 [0, 4] [0, 2, 4, 5])
      xyzw = C.vcat [x, y, z, w] :: SX
      ov = C.vcat o :: SX
  mx1 <- MX.symVec"xyzw" 4
  mx2 <- MX.symSparsity "xyzw" sp
  mx3 <- MX.symMat"xyzw" 1 4
  mx4 <- MX.symSparsity "xyzw" spT
  mx5 <- MX.symMat"xyzw" 2 2
  mx6 <- MX.symSparsity "xyzw" (SX.sparsity (C.reshape inp 3 2 :: SX))
  return Fixture
    { sxin = Map.fromList
        [ ("column dense", xyzw), ("column sparse", inp), ("row dense", SX.t xyzw), ("row sparse", SX.t inp)
        , ("matrix dense", C.reshape xyzw 2 2), ("matrix sparse", C.reshape inp 3 2) ]
    , sxout = Map.fromList
        [ ("column dense", ov), ("column sparse", outp), ("row dense", SX.t ov), ("row sparse", SX.t outp)
        , ("matrix dense", C.reshape ov 2 2), ("matrix sparse", C.reshape outp 3 2) ]
    , mxin = Map.fromList
        [ ("column dense", mx1), ("column sparse", mx2), ("row dense", mx3), ("row sparse", mx4)
        , ("matrix dense", mx5), ("matrix sparse", mx6) ]
    , mxout = Map.fromList
        [ ("column dense", \v -> C.vcat (outList v)), ("column sparse", temp1)
        , ("row dense", \v -> C.hcat (outList v)), ("row sparse", temp2)
        , ("matrix dense", \v -> C.reshape (C.vcat (outList v) :: MX) 2 2)
        , ("matrix sparse", \v -> C.reshape (temp1 v) 3 2) ]
    }

jacobians :: String -> String -> [Double] -> DM
jacobians inputtype outputtype n = DM.new $ case inputtype ++ " " ++ outputtype of
  "dense dense" -> [[1, 0, 0, 0], [1, 4 * y, 0, 0], [1, 6 * y * y, 12 * z * z * z, 0], [0, 0, 0, 1]]
  "dense sparse" -> [[1, 0, 0, 0], [0, 0, 0, 0], [1, 4 * y, 0, 0], [0, 0, 0, 0], [1, 6 * y * y, 12 * z * z * z, 0], [0, 0, 0, 1]]
  "sparse dense" -> [[1, 0, 0, 0, 0, 0], [1, 0, 4 * y, 0, 0, 0], [1, 0, 6 * y * y, 0, 12 * z * z * z, 0], [0, 0, 0, 0, 0, 1]]
  _ -> [ [1, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0], [1, 0, 4 * y, 0, 0, 0], [0, 0, 0, 0, 0, 0]
       , [1, 0, 6 * y * y, 0, 12 * z * z * z, 0], [0, 0, 0, 0, 0, 1] ]
  where
    y = n !! 1
    z = n !! 2

nonzeroIndicator :: DM -> DM
nonzeroIndicator j = DM.new (map (map (\v -> if v /= 0 then 1 else 0 :: Double)) (fullDM j))

jacobianOld :: Function.Function -> Int -> Int -> Function.Function
jacobianOld f i j =
  Function.factory f (Function.name f ++ "_jac") (Function.nameIn f)
    (("jac:" ++ Function.nameOutAt f j ++ ":" ++ Function.nameInAt f i) : Function.nameOut f)

hessianOld :: Function.Function -> Int -> Int -> Function.Function
hessianOld f i j =
  Function.factory f (Function.name f ++ "_hess") (Function.nameIn f)
    ( ("hess:" ++ Function.nameOutAt f j ++ ":" ++ Function.nameInAt f i ++ ":" ++ Function.nameInAt f i)
    : ("grad:" ++ Function.nameOutAt f j ++ ":" ++ Function.nameInAt f i)
    : Function.nameOut f )

seeds :: [[Double]]
seeds = [[1, 0, 0, 0], [0, 2, 0, 0], [1.2, 4.8, 7.9, 4.6]]

seedList :: Sparsity -> [DM]
seedList sp = [DM.newWith sp (DM.new s) | s <- seeds]

callDM :: Function.Function -> [DM] -> IO [DM]
callDM f xs = C.orThrow (Function.call f xs)

adOpts :: String -> Map.Map String Value
adOpts mode = Map.fromList [("ad_weight", C.toValue w), ("ad_weight_sp", C.toValue w)]
  where w = if mode == "forward" then 0 else 1 :: Int

-- eval_sx / eval_mx: a function of the symbolic outputs and their sweeps
testEvalSX :: Fixture -> IO ()
testEvalSX fx = forM_ combos $ \(is, os, it, ot) -> do
  let n = [1.2, 2.3, 7, 1.4]
      f = Function.new "f" [sxin fx Map.! key is it] [sxout fx Map.! key os ot]
      fin = DM.newWith (Function.sparsityIn f 0) (DM.new n)
      r = C.apply1 f [fin] :: DM
      j = jacobians it ot n
  y <- SX.symSparsity "y" (Function.sparsityIn f 0)
  let fseeds = seedList (Function.sparsityIn f 0)
      aseeds = seedList (Function.sparsityOut f 0)
      res = C.apply1 f [y] :: SX
      fwd = C.forward [res] [y] [[SX.new s] | s <- fseeds] :: [[SX]]
      adj = C.reverse [res] [y] [[SX.new s] | s <- aseeds] :: [[SX]]
      -- WART: without the signature, the LitDefault of Function.new types e as Double
      evalAt :: SX -> DM
      evalAt e = C.apply1 (Function.new "fe" [y] [e]) [fin]
  checkArray r (evalAt res)
  forM_ (zip fwd fseeds) $ \(s, seed) -> checkArrayTol 1e-10 "AD" (C.vec (evalAt (head s))) (C.mtimes j (C.vec seed))
  forM_ (zip adj aseeds) $ \(s, seed) -> checkArrayTol 1e-10 "AD" (C.vec (evalAt (head s))) (C.mtimes (DM.t j) (C.vec seed))

testEvalMX :: Fixture -> IO ()
testEvalMX fx = forM_ combos $ \(is, os, it, ot) -> do
  let n = [1.2, 2.3, 7, 1.4]
      inp = mxin fx Map.! key is it
      f = Function.new "f" [inp] [(mxout fx Map.! key os ot) inp]
      fin = DM.newWith (Function.sparsityIn f 0) (DM.new n)
      r = C.apply1 f [fin] :: DM
      j = jacobians it ot n
  y <- MX.symSparsity "y" (Function.sparsityIn f 0)
  let fseeds = seedList (Function.sparsityIn f 0)
      aseeds = seedList (Function.sparsityOut f 0)
      res = C.apply1 f [y] :: MX
      fwd = C.forward [res] [y] [[MX.new s] | s <- fseeds] :: [[MX]]
      adj = C.reverse [res] [y] [[MX.new s] | s <- aseeds] :: [[MX]]
      evalAt :: MX -> DM
      evalAt e = C.apply1 (Function.new "fe" [y] [e]) [fin]
  checkArray r (evalAt res)
  forM_ (zip fwd fseeds) $ \(s, seed) -> checkArrayTol 1e-10 "AD" (C.vec (evalAt (head s))) (C.mtimes j (C.vec seed))
  forM_ (zip adj aseeds) $ \(s, seed) -> checkArrayTol 1e-10 "AD" (C.vec (evalAt (head s))) (C.mtimes (DM.t j) (C.vec seed))

testEvalSXReduced :: Fixture -> IO ()
testEvalSXReduced fx = forM_ combos $ \(is, os, it, ot) -> do
  let n = [1.2, 2.3, 7, 1.4]
      inp = mxin fx Map.! key is it
      f = Function.new "f" [inp] [(mxout fx Map.! key os ot) inp]
      fin = DM.newWith (Function.sparsityIn f 0) (DM.new n)
      r = C.apply1 f [fin] :: DM
  y <- SX.symSparsity "y" (Function.sparsityIn f 0)
  let res = C.apply1 f [y] :: SX
  _ <- evaluate (length (C.forward [res] [y] ([] :: [[SX]]) :: [[SX]]))
  _ <- evaluate (length (C.reverse [res] [y] ([] :: [[SX]]) :: [[SX]]))
  _ <- evaluate (Function.new "fe" [y] [res])
  checkArray r (C.apply1 f [fin])

testJacobian :: Fixture -> IO ()
testJacobian fx = forM_ combos $ \(is, os, it, ot) -> forM_ ["forward", "reverse"] $ \mode -> do
  let n = [1.2, 2.3, 7, 4.6]
      f = Function.newWith "f" [sxin fx Map.! key is it] [sxout fx Map.! key os ot] (adOpts mode)
      jin = DM.newWith (Function.sparsityIn f 0) (DM.new n)
  jout <- head <$> callDM (jacobianOld f 0 0) [jin]
  checkArrayTol 1e-10 ("Jacobian mode " ++ mode ++ " input " ++ key is it ++ " output " ++ key os ot) jout (jacobians it ot n)

testJacobianSX :: Fixture -> IO ()
testJacobianSX fx = forM_ combos $ \(is, os, it, ot) -> do
  let n = [1.2, 2.3, 7, 4.6]
      inp = sxin fx Map.! key is it
      jf = Function.new "Jf" [inp] [C.jacobian (sxout fx Map.! key os ot) inp :: SX]
      jin = DM.newWith (Function.sparsityIn jf 0) (DM.new n)
  checkArrayTol 1e-10 "jacobian" (C.apply1 jf [jin]) (jacobians it ot n)

testJacSparsity :: Fixture -> IO ()
testJacSparsity fx = forM_ combos $ \(is, os, it, ot) -> do
  let f = Function.new "f" [sxin fx Map.! key is it] [sxout fx Map.! key os ot]
      j = jacobians it ot [1.2, 2.3, 7, 4.6]
  checkArrayTol 1e-10 "jacsparsity" (DM.onesSparsity (Function.jacSparsityBlock f 0 0)) (nonzeroIndicator j)

testJacobianMX :: Bool -> Fixture -> IO ()
testJacobianMX withSparsity fx = forM_ combos $ \(is, os, it, ot) -> forM_ ["forward", "reverse"] $ \mode -> do
  let n = [1.2, 2.3, 7, 4.6]
      inp = mxin fx Map.! key is it
      f = Function.newWith "f" [inp] [(mxout fx Map.! key os ot) inp] (adOpts mode)
      jin = DM.newWith (Function.sparsityIn f 0) (DM.new n)
      j = jacobians it ot n
  jout <- head <$> callDM (jacobianOld f 0 0) [jin]
  checkArrayTol 1e-10 ("Jacobian mode " ++ mode ++ " input " ++ key is it ++ " output " ++ key os ot) jout j
  when withSparsity $
    checkArrayTol 1e-10 "jacsparsity" (DM.onesSparsity (Function.jacSparsityBlock f 0 0)) (nonzeroIndicator j)

testHessian :: IO ()
testHessian = do
  x <- SX.sym "x"
  y <- SX.sym "y"
  z <- SX.sym "z"
  let f = Function.new "f" [C.vcat [x, y, z] :: SX] [x + 2 * y ** 3 + 3 * z ** 4]
      j = jacobianOld f 0 0
  m <- MX.symVec"m" 3
  let jt = head (C.apply j [m]) :: MX
      jtf = Function.new "JT" [m] [MX.t jt]
  _ <- callDM jtf [DM.new [1.2, 2.3, 7 :: Double]]
  _ <- callDM (jacobianOld jtf 0 0) [DM.new [1.2, 2.3, 7 :: Double]]
  ok

-- An SX input with x at row 0 and y at row 3
sparseInput :: SX -> SX -> SX
sparseInput x y = C.modify (SX.newWith (5 :: Int) (1 :: Int)) $ \m -> C.writeAt2 m 0 0 x >> C.writeAt2 m 3 0 y

testBugShape :: IO ()
testBugShape = do
  x <- SX.sym "x"
  y <- SX.sym "y"
  let f = Function.new "f" [sparseInput x y] [C.vcat [x + y, x, y] :: SX]
  _ <- callDM (jacobianOld f 0 0) [DM.newWith (Function.sparsityIn f 0) (DM.new [2, 7 :: Double])]
  assertEqual "Jacobian shape bug" 3 (Function.size1Out f 0)
  assertEqual "Jacobian shape bug" 1 (Function.size2Out f 0)

testBugGlibc :: IO ()
testBugGlibc = do
  x <- SX.sym "x"
  y <- SX.sym "y"
  let f = Function.new "f" [sparseInput x y] [C.vcat [x + y, x, y] :: SX]
  _ <- callDM (jacobianOld f 0 0) [DM.newWith (Function.sparsityIn f 0) (DM.new [2, 7 :: Double])]
  _ <- evaluate (jacobianOld (Function.new "f" [sparseInput x y] [C.vcat [x + y, x, y] :: SX]) 0 0)
  ok

testRepmat :: IO ()
testRepmat = do
  x <- MX.symMat"x" 2 2
  forM_ [MX.t x + C.repmatWith (MX.zerosWith 2 1) 1 2] $ \e -> forM_ [0, 1 :: Int] $ \weight -> do
    let f = Function.newWith "f" [C.vec x :: MX] [e] (Map.fromList [("ad_weight_sp", C.toValue weight)])
        j0 = Function.jacSparsityBlock f 0 0
        j1 = Function.jacSparsityBlock (Function.expand f) 0 0
    -- the spy printouts of the Python test are left out (Sparsity.spy is pure, see the wart list)
    assertBool "is_equal" (Sparsity.isEqual j0 j1)

-- ---- test_MX ----

-- | What the sweeps need from SX or MX symbolics, so that they are written once
data Sym m = Sym
  { symS :: String -> Sparsity -> IO m
  , callS :: Function.Function -> [m] -> Bool -> [m]
  , fwdS :: [m] -> [m] -> [[m]] -> Map.Map String Value -> [[m]]
  , revS :: [m] -> [m] -> [[m]] -> Map.Map String Value -> [[m]]
  , mkS :: String -> [m] -> [m] -> Function.Function
  , evalCheckS :: [[m]] -> IO ()
  }

mxSym :: Sym MX
mxSym = Sym MX.symSparsity (\f a i -> Function.callSymbolicWith f a i False) C.forwardWith C.reverseWith
  Function.new (checkEvalMx . C.vvcat . map (\e -> C.vvcat e :: MX))

sxSym :: Sym SX
sxSym = Sym SX.symSparsity (\f a i -> Function.callSymbolicWith f a i False) C.forwardWith C.reverseWith
  Function.new (\_ -> ok)

-- | A random DM with the given sparsity
randSp :: Rng -> Sparsity -> IO DM
randSp g sp = DM.newWith sp <$> randDM g (Sparsity.nnz sp) 1

checkSerialize :: Function.Function -> [DM] -> IO ()
checkSerialize f inputs = do
  let s = Function.serializeWith f (Map.fromList [("debug", C.toValue True)])
      f2 = Function.deserialize s
  a <- callDM f inputs
  b <- callDM f2 inputs
  forM_ (zip3 [0 :: Int ..] a b) $ \(i, u, v) -> checkArrayTol 0.5e-16 ("serialize " ++ show i) u v

checkEvalMx :: MX -> IO ()
checkEvalMx e = do
  let args = C.symvar e :: [MX]
      f = Function.new "f" args [e]
  -- WART: with no symbols, callSymbolic gets an empty list: the type families pick the MX overload,
  -- but the C++ dispatcher takes the first overload accepting an empty list (numeric) and the result
  -- does not convert; nothing to substitute then, so the check is trivially true
  unless (null args) $ checkEvalMxArgs e args f

checkEvalMxArgs :: MX -> [MX] -> Function.Function -> IO ()
checkEvalMxArgs e args f = do
  newArgs <- mapM (\a -> MX.symSparsity (MX.name a) (MX.sparsity a)) args
  let mxEval = head (Function.callSymbolicWith f newArgs True False) :: MX
      ev = head (C.substituteList [mxEval] newArgs args) :: MX
  checkIdenticalMx ev e

checkIdenticalMx :: MX -> MX -> IO ()
checkIdenticalMx a b = do
  let ser :: MX -> String
      ser e = Function.serialize (Function.new "f" (C.symvar e :: [MX]) [e])
  assertBool "identical mx" (ser a == ser b)

removeFirst, removeLast :: Sparsity -> Sparsity
removeFirst x
  | Sparsity.numel x > 0 = DM.sparsity (C.modify (DM.new x) (\m -> C.writeAt2 m 0 0 (DM.newWith (1 :: Int) (1 :: Int))))
  | otherwise = x
removeLast x
  | Sparsity.nnz x > 0 =
      let r = last (Sparsity.row x)
          c = last (Sparsity.getCol x)
      in DM.sparsity (C.modify (DM.new x) (\m -> C.writeAt2 m (ix r) (ix c) (DM.newWith (1 :: Int) (1 :: Int))))
  | otherwise = x

-- | First-order sweeps of f with symbolic seeds, checked against J_; random evaluations are stored by seed sparsity
firstOrder :: String -> Sym m -> Function.Function -> Int -> [DM] -> DM -> IORef (Map.Map (Int, Int) [[DM]]) -> IO ()
firstOrder label s f ndir values j storage =
  forM_ [(a, b) | a <- [0 .. 2], b <- [0 .. 2]] $ \(a, b) -> do
    let spmods = [id, removeFirst, removeLast]
        spmod = spmods !! a
        spmod2 = spmods !! b
    fseeds <- forM [1 .. ndir] $ \_ -> forM [0 .. Function.nIn f - 1] $ \i -> symS s "f" (spmod (Function.sparsityIn f i))
    aseeds <- forM [1 .. ndir] $ \_ -> forM [0 .. Function.nOut f - 1] $ \i -> symS s "a" (spmod2 (Function.sparsityOut f i))
    inputss <- forM [0 .. Function.nIn f - 1] $ \i -> symS s "i" (Function.sparsityIn f i)
    let notSX = not (Function.isA f "SXFunction")
        opts = Map.fromList [("always_inline", C.toValue notSX)]
        res = callS s f inputss notSX
        fwdsens = fwdS s res inputss fseeds opts
        adjsens = revS s res inputss aseeds opts
    g <- newRng 1
    fseed <- forM [1 .. ndir] $ \_ -> randSp g (spmod (Function.sparsityIn f 0))
    aseed <- forM [1 .. ndir] $ \_ -> randSp g (spmod2 (Function.sparsityOut f 0))
    let vin = inputss ++ concat [fs ++ as | (fs, as) <- zip fseeds aseeds]
        vout = res ++ concat [fw ++ ad | (fw, ad) <- zip fwdsens adjsens]
        vf = mkS s "vf" vin vout
        vfIn = values ++ concat [[fs] ++ replicate (length values - 1) 0 ++ [as, 0] | (fs, as) <- zip fseed aseed]
    vfOut <- callDM vf vfIn
    evalCheckS s fwdsens
    evalCheckS s adjsens
    checkSerialize vf vfIn
    let nres = length res
        nin = length inputss
        offsets = [nres + 2 * d * nin | d <- [0 .. ndir - 1]]
    forM_ (zip3 [0 :: Int ..] offsets (zip fseed aseed)) $ \(d, off, (fs, as)) -> do
      checkArrayTol 1e-10 (label ++ " eval Fwd " ++ show d ++ " seeds " ++ show (a, b) ++ " " ++ Function.className f) (C.vec (vfOut !! off)) (C.mtimes j (C.vec fs))
      checkArrayTol 1e-10 (label ++ " eval Adj " ++ show d ++ " seeds " ++ show (a, b) ++ " " ++ Function.className f) (C.vec (vfOut !! (off + nin))) (C.mtimes (DM.t j) (C.vec as))
    assertEqual "n_out" (Function.nOut vf) (nres + 2 * ndir * nin)
    g2 <- newRng 1
    vfIn2 <- forM [0 .. Function.nIn vf - 1] $ \i -> randSp g2 (Function.sparsityIn vf i)
    vfOut2 <- callDM vf vfIn2
    checkSerialize vf vfIn2
    modifyIORef storage (Map.insertWith (flip (++)) (a, b) [vfOut2])

data Case = Case [DM] MX MX Bool

testMX :: IO ()
testMX = do
  x <- MX.symVec"x" 2
  y <- MX.symMat"y" 2 2
  let sq v = v ** 2 :: MX
      mtimes a b = C.mtimes a b :: MX
      f1 = Function.new "f1" [x, y] [x + y !. (0, 0), mtimes y x]
      f1NonInline = Function.newWith "f1" [x, y] [x + y !. (0, 0), mtimes y x] (Map.fromList [("never_inline", C.toValue True)])
      f2 = Function.new "f2" [x, y] [mtimes (MX.zerosWith 0 2) x]
      f3 = Function.new "f3" [x, y] [MX.zerosWith 0 0, mtimes y x]
      f4 = Function.new "f4" [x, y] [MX.zerosWith 0 2, mtimes y x]
      ndir = 2
      in1 = [x, y]
      v1 = [DM.new [1.1, 1.3 :: Double], DM.new [[0.7, 1.5], [2.1, 0.9 :: Double]]]
      w = C.modify x $ \m -> C.writeAt m 1 (x ! 1 * 2)
      w2 = C.modify x $ \m -> C.writeAt m 1 (x ! 1 * x ! 0)
      ww = C.modify x $ \m -> C.writeAt m (list [0, 1]) (x ! list [0, 1] * x)
      wwf = C.modify x $ \m -> C.writeAt m (list [1, 0]) (x ! list [1, 0] * x)
      wwr = C.modify x $ \m -> C.writeAt m (list [0, 0, 1, 1]) (x ! list [0, 0, 1, 1] * 2)
      yy = C.modify y $ \m -> C.writeAt2 m all_ 0 x
      yy2 = C.modify y $ \m -> C.writeAt2 m all_ 0 (sq x)
      yyy = C.modify y $ \m -> C.writeAt2 m (list [1, 0]) 0 x
      yNz = C.modify (sin y) $ \m -> C.writeNz m (list [2, 1]) (C.vcat [x ! 1, x ! 0])
      yNzx = C.modify (sin x) $ \m -> C.writeNz m 1 (sq (x ! 0))
      yNzs = C.modify (sin y) $ \m -> MX.setNz m (C.vcat [x ! 1, x ! 0]) (y !. (all_, 0))
      yNzxs = C.modify (sin x) $ \m -> MX.setNz m (sq (x ! 0)) (y !. (1, 0))
      xx = C.hcat [sin x, cos x] :: MX
      z = MX.newWith (1 :: Int) (1 :: Int)
      eye2 = MX.new (DM.eye 2)
      v2 = [head v1, DM.new [[1, 1.5], [0, 0.9 :: Double]]]
      t1 = Sparsity.triplet 2 1 [1] [0]
      t2 = Sparsity.triplet 2 2 [1, 1] [0, 1]
      t3 = Sparsity.triplet 2 2 [0, 1, 1] [0, 0, 1]
      bc :: [[MX]] -> MX
      bc rows = C.blockcat rows
      blk16 = [z, x ! 1 * 2] : replicate 14 [z, z] ++ [[x ! 0 * 2, z]]
      spd rows = MX.new (C.sparsify (DM.new (rows :: [[Double]])) :: DM)
      sp01 = spd [[0, 1], [1, 0]]
      t v = MX.t v
      -- WART: helpers over the index argument (getNz v i = MX.getNz v i) default the index to Int
      ynz k = MX.getNz y (ix k)
      cases =
        [ Case v1 (C.sparsityCast (sq x) (MX.sparsity sp01)) (C.sparsityCast x (MX.sparsity (spd [[0, 0], [1, 0], [0, 1], [0, 0]])) * 2) True
        , Case v1 (C.apply f1NonInline [sq x, y] !! 1) (y * 2 * C.vcat [t x, t x]) True
        , Case v2 (MX.getWith xx (y !. (all_, 0)) all_) (bc [[0, cos (x ! 1)], [cos (x ! 0), 0], [0, -sin (x ! 1)], [-sin (x ! 0), 0]]) False
        , Case v2 (MX.getWith xx all_ (y !. (all_, 0))) (bc [[-sin (x ! 0), 0], [0, -sin (x ! 1)], [cos (x ! 0), 0], [0, cos (x ! 1)]]) False
        , Case v2 (MX.getWith xx (y !. (all_, 0)) (y !. (all_, 0))) (bc [[0, -sin (x ! 1)], [-sin (x ! 0), 0], [0, cos (x ! 1)], [cos (x ! 0), 0]]) False
        , Case v1 yNz (bc [[z, z], [1, z], [z, 1], [z, z]]) True
        , Case v1 yNzx (bc [[cos (x ! 0), z], [x ! 0 * 2, z]]) True
        , Case [DM.new [2, 1 :: Double], v1 !! 1] (MX.getNz y x) (MX.newWith (2 :: Int) (2 :: Int)) False
        , Case v2 (MX.getNz (sin x) (y !. (all_, 0))) (bc [[0, cos (x ! 1)], [cos (x ! 0), 0]]) False
        , Case [head v1, DM.new [[2, 1.5], [1, 0.9 :: Double]]] yNzs (bc [[0, 0], [1, 0], [0, 1], [0, 0]]) False
        , Case [head v1, DM.new [[0, 1.5], [1, 0.9 :: Double]]] yNzxs (bc [[cos (x ! 0), 0], [x ! 0 * 2, 0]]) False
        , Case [head v1, DM.new [[1, 1.5], [1, 0.9 :: Double]]] (MX.getNz x (y !. (all_, 0))) (bc [[0, 1], [0, 1]]) False
        , Case v1 x eye2 True
        , Case v1 (t x) eye2 True
        , Case v1 (sq x) (C.diag x * 2) True
        , Case v1 (MX.attachAssert (sq x) 1) (C.diag x * 2) True
        , Case v1 (t (sq x)) (C.diag x * 2) True
        , Case v1 (C.reshape x 1 2) eye2 True
        , Case v1 (C.reshape (sq x) 1 2) (C.diag x * 2) True
        , Case v1 (x + ynz 0) eye2 True
        , Case v1 (x + y !. (0, 0)) eye2 True
        , Case v1 (x + x) (eye2 * 2) True
        , Case v1 (sq x + x) (C.diag x * 2 + eye2) True
        , Case v1 (x * x) (C.diag x * 2) True
        , Case v1 (x * ynz 0) (eye2 * ynz 0) True
        , Case v1 (x * y !. (0, 0)) (eye2 * y !. (0, 0)) True
        , Case v1 (x ! 0) (eye2 !. (0, all_)) True
        , Case v1 (sq x ! 0) (C.hcat [x ! 0 * 2, z]) True
        , Case v1 (x ! 0 + x ! 1) (MX.onesWith 1 2) True
        , Case v1 (sin (C.repmatWith (sq x) 1 3)) (C.repmatWith (cos (C.diag (sq x)) * 2 * C.diag x) 3 1) True
        , Case v1 (sin (C.repsumWith (t (sq x)) 1 2)) (cos (sq (x ! 0) + sq (x ! 1)) * 2 * t x) True
        , Case v1 (C.vcat [x ! 1, x ! 0]) sp01 True
        , Case v1 (C.vertsplitWith x [0, 1, 2 :: Int] !! 1) (spd [[0, 1]]) True
        , Case v1 (C.vcat [sq (x ! 1), sq (x ! 0)]) (bc [[z, x ! 1 * 2], [x ! 0 * 2, z]]) True
        , Case v1 (C.vertsplitWith (sq x) [0, 1, 2 :: Int] !! 1) (bc [[z, x ! 1 * 2]]) True
        , Case v1 ((C.vertsplitWith (sq x) [0, 1, 2 :: Int] !! 1) ** 3) (bc [[z, (x ! 1) ** 5 * 6]]) True
        , Case v1 (t (C.hcat [x ! 1, x ! 0])) sp01 True
        , Case v1 (t (C.hcat [sq (x ! 1), sq (x ! 0)])) (bc [[z, x ! 1 * 2], [x ! 0 * 2, z]]) True
        , Case v1 (C.dcat [sq (x ! 1), y, sq (x ! 0)]) (bc blk16) True
        , Case v1 (x ! list [0, 1]) (spd [[1, 0], [0, 1]]) True
        , Case v1 (sq x ! list [0, 1]) (C.diag x * 2) True
        , Case v1 (x ! list [0, 0, 1, 1]) (spd [[1, 0], [1, 0], [0, 1], [0, 1]]) True
        , Case v1 (sq x ! list [0, 0, 1, 1]) (bc [[x ! 0 * 2, z], [x ! 0 * 2, z], [z, x ! 1 * 2], [z, x ! 1 * 2]]) True
        , Case v1 wwr (spd [[2, 0], [0, 2]]) True
        , Case v1 (x ! list [1, 0]) sp01 True
        , Case v1 (x !. (list [1, 0], 0)) sp01 True
        , Case v1 w (spd [[1, 0], [0, 2]]) True
        , Case v1 w2 (bc [[1, z], [x ! 1, x ! 0]]) True
        , Case v1 ww (C.diag x * 2) True
        , Case v1 wwf (C.vcat [t (x ! list [1, 0]), t (x ! list [1, 0])]) True
        , Case v1 (yy !. (all_, 0)) eye2 True
        , Case v1 (yy2 !. (all_, 0)) (C.diag x * 2) True
        , Case v1 (yyy !. (all_, 0)) sp01 True
        , Case v1 (mtimes y x) y True
        , Case v1 (mtimes (t x) (t y)) y True
        , Case v1 (C.mac y x (MX.zerosSparsity t1)) (MX.get y t2) True
        , Case v1 (C.mac (t x) (t y) (MX.zerosSparsity (Sparsity.t t1))) (MX.get y t2) True
        , Case v1 (mtimes (MX.get y t3) x) (MX.get y t3) True
        , Case v1 (mtimes (t x) (t (MX.get y t3))) (MX.get y t3) True
        , Case v1 (mtimes y (sq x)) (y * 2 * C.vcat [t x, t x]) True
        , Case v1 (sin x) (C.diag (cos x)) True
        , Case v1 (sin (sq x)) (C.diag (cos (sq x) * 2 * x)) True
        , Case v1 (x * y !. (all_, 0)) (C.diag (y !. (all_, 0))) True
        , Case v1 (x * MX.getNz y (list [0, 1])) (C.diag (MX.getNz y (list [0, 1]))) True
        , Case v1 (x * MX.getNz y (list [1, 0])) (C.diag (MX.getNz y (list [1, 0]))) True
        , Case v1 (x * y !. (list [0, 1], 0)) (C.diag (y !. (list [0, 1], 0))) True
        , Case v1 (x * y !. (list [1, 0], 0)) (C.diag (y !. (list [1, 0], 0))) True
        , Case v1 (C.dot x x) (t (x * 2)) True
        , Case v1 (C.dot (sq x) x) (t (sq x * 3)) True
        , Case v1 (C.det (C.hcat [x, MX.new (DM.new [1, 2 :: Double])])) (MX.new (DM.new [[2, -1 :: Double]])) True
        , Case v1 (C.det (C.hcat [C.vcat [x ! 0, 1], C.vcat [1, x ! 1]])) (C.hcat [x ! 1, x ! 0]) True
        , Case v1 (C.apply f1 in1 !! 1) y True
        , Case v1 (C.apply f1 [sq x, y] !! 1) (y * 2 * C.vcat [t x, t x]) True
        , Case v1 (head (C.apply f2 in1)) (MX.zerosWith 0 2) True
        , Case v1 (head (C.apply f2 [sq x, y])) (MX.zerosWith 0 2) True
        , Case v1 (head (C.apply f3 in1)) (MX.zerosWith 0 2) True
        , Case v1 (head (C.apply f3 [sq x, y])) (MX.zerosWith 0 2) True
        , Case v1 (head (C.apply f4 in1)) (MX.zerosWith 0 2) True
        , Case v1 (head (C.apply f4 [sq x, y])) (MX.zerosWith 0 2) True
        , Case v1 (C.vcat [x, MX.new (DM.newWith (0 :: Int) (1 :: Int))]) eye2 True
        , Case v1 (C.project (sq x) (DM.sparsity (C.sparsify (DM.new [0, 1 :: Double]) :: DM))) (bc [[z, z], [z, x ! 1 * 2]]) True
        , Case v1 (C.dot x (y !. (all_, 0))) (t (y !. (all_, 0))) True
        , Case v1 (t (MX.getNz x [[1, 0 :: Int]]) * MX.getNz y [[0, 2 :: Int]]) (bc [[z, ynz 0], [ynz 2, z]]) True
        -- x.get_nz(false, diag(vertcat(1, 0))) * y.get_nz(false, diag(vertcat(0, 2))): see AD.MX_sparse_index
        , Case v1 (C.kron x y) (C.hcat [C.vec (C.vcat [y, MX.newWith (2 :: Int) (2 :: Int)]) :: MX, C.vec (C.vcat [MX.newWith (2 :: Int) (2 :: Int), y]) :: MX]) True
        , Case v1 (C.kron y x) (C.vcat [y !. (0, 0) * eye2, y !. (1, 0) * eye2, y !. (0, 1) * eye2, y !. (1, 1) * eye2]) True
        , Case v1 (C.kronContract (C.kron x y) y True) (C.sumsqr y * eye2) True
        , Case v1 (C.kronContract (C.kron x y) x False) (mtimes (C.vec y * 2) (t x)) True
        ]
  forM_ (zip [0 :: Int ..] cases) $ \(ci, Case values outp jac withSx) -> do
    let fun0 = Function.new "fun" in1 [outp]
        shifted = map (+ 1e-300) in1
        outEval = head (Function.callSymbolicWith fun0 shifted True False) :: MX
        here what = "case " ++ show ci ++ ": " ++ what
    forM_ [outp, outEval] $ \o -> do
      checkEvalMx o
      let fun = Function.new "fun" in1 [o, jac]
          funAd = [Function.newWith "fun" in1 [o, jac] (adOpts mode) | mode <- ["forward", "reverse"]]
          expandF f = Function.expandWith f ("expand_" ++ Function.name f) Map.empty
      funOut <- callDM fun values
      when withSx $ do
        funsxOut <- callDM (Function.expandWith fun "expand_fun" Map.empty) values
        checkArrayTol 1e-10 (here "expand output 0") (head funOut) (head funsxOut)
        checkArrayTol 1e-10 (here "expand output 1") (funOut !! 1) (funsxOut !! 1)
      checkSerialize fun values
      let j = funOut !! 1
      storage <- newIORef Map.empty
      forM_ (fun : [expandF fun | withSx]) $ \f -> do
        _ <- evaluate (Function.forward f ndir)
        _ <- evaluate (Function.reverse f ndir)
        if Function.isA f "MXFunction"
          then firstOrder (here "") mxSym f ndir values j storage
          else firstOrder (here "") sxSym f ndir values j storage
      -- The seeds of the same sparsity give the same sensitivities for MX and SX sweeps
      st <- readIORef storage
      forM_ (Map.elems st) $ \outs -> forM_ (tail outs) $ \other -> forM_ (zip3 [0 :: Int ..] (head outs) other) $ \(k, a, b) ->
        unless ((DM.numel b == 0 && DM.nnz (C.sparsify a :: DM) == 0) || (DM.numel a == 0 && DM.nnz (C.sparsify b :: DM) == 0)) $
          checkArrayTol 1e-10 (here ("first-order, output(" ++ show k ++ ")")) (C.sparsify a) (C.sparsify b)
      forM_ [(e, ind) | e <- if withSx then [False, True] else [False], ind <- [0, 1]] $ \(e, ind) -> do
        let f = (if e then expandF else id) (funAd !! ind)
            jf = jacobianOld f 0 0
        jfOut <- callDM jf values
        checkSerialize jf values
        checkArrayTol 1e-10 (here "Jacobian") (head jfOut) j
        checkArrayTol 1e-10 (here ("Jacobian sparsity " ++ show ind)) (DM.onesSparsity (Function.sparsityOut jf 0)) (DM.onesSparsity (DM.sparsity j))
        checkArrayTol 1e-10 (here "jac_sparsity") (DM.onesSparsity (Function.jacSparsityBlock f 0 0)) (DM.onesSparsity (DM.sparsity j))
      unless (MX.isEmpty o) $ do
        let si = head (Sparsity.row (MX.sparsity o))
            sj = head (Sparsity.getCol (MX.sparsity o))
            sk = si * MX.size2 o + sj
        hs <- forM [(e, mode) | e <- if withSx then [False, True] else [False], mode <- ["forward", "reverse"]] $ \(e, mode) -> do
          let f0 = Function.newWith "fun" in1 [o !. (ix si, ix sj), t (jac !. (ix sk, all_))] (adOpts mode)
              f = (if e then expandF else id) f0
          _ <- callDM f values
          let hf = hessianOld f 0 0
          hOut <- callDM hf values
          checkSerialize hf values
          return (head hOut)
        forM_ hs $ \h -> checkArrayTol 1e-10 (here "Hessian") h (head hs)

tests :: [Test]
tests =
  [ test "AD.SXeval_sx" (fixture >>= testEvalSX)
  , test "AD.MXeval_mx" (fixture >>= testEvalMX)
    -- known bug in casadi (not implemented), skipped as in C#
  , test "AD.MXeval_sx" (skip "known bug (not implemented)")
  , test "AD.MXeval_sx_reduced" (fixture >>= testEvalSXReduced)
  , test "AD.Jacobian" (fixture >>= testJacobian)
  , test "AD.jacobianSX" (fixture >>= testJacobianSX)
  , test "AD.jacsparsity" (fixture >>= testJacSparsity)
  , test "AD.JacobianMX" (fixture >>= testJacobianMX False)
  , test "AD.jacsparsityMX" (fixture >>= testJacobianMX True)
  , test "AD.hessian" testHessian
  , test "AD.bugshape" testBugShape
  , test "AD.bugglibc" testBugGlibc
    -- second-order sweeps and codegen (run_slow in C#) are left out of the Haskell port
  , test "AD.MX" testMX
    -- WART: get_nz with a sparse index matrix (diag(vertcat(1, 0))) cannot be written: the IM position takes
    -- Int | [Int] | [[Int]] | Sparsity, not DM, and [[Int]] is dense, so the index has 4 nonzeros instead of 2
  , test "AD.MX_sparse_index" (skip "WART: no sparse index matrix (IM) argument")
  , test "AD.repmat" testRepmat
  ]
