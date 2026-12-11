{-# LANGUAGE RankNTypes #-}
-- | Port of test/dotnet/MXTest.cs (test/python/mx.py, first part)
module MXTest (tests) where

import CasadiTest
import qualified Casadi as C
import qualified Casadi.DM as DM
import qualified Casadi.SX as SX
import qualified Casadi.MX as MX
import qualified Casadi.Function as Function
import qualified Casadi.Sparsity as Sparsity
import Casadi (DM, SX, MX, Sparsity, (!), (!.), all_, range, list)
import Casadi.Matrix (Matrix)
import Control.Monad (forM, forM_, when)
import Data.List (transpose)
import qualified Data.Map.Strict as Map

-- | A unary operation, the same for MX and its DM reference: one definition for both (Matrix m)
data Op1 = Op1 String Bool (forall m. Matrix m => m -> m)

data Op2 = Op2 String (forall m. Matrix m => m -> m -> m)

-- | A named slice, the same for MX and its DM reference
data Slc = Slc String (forall m. Matrix m => m -> m)

pool :: [Op1]
pool =
  [ Op1 "sqrt" False sqrt
  , Op1 "sin" False sin
  , Op1 "cos" False cos
  , Op1 "tan" False tan
  , Op1 "arctan" False atan
  , Op1 "arcsin" False asin
  , Op1 "arccos" False acos
  , Op1 "exp" False exp
  , Op1 "log" True log
  , Op1 "x^0" True (** 0)
  , Op1 "^1" False (** 1)
  , Op1 "^-2" True (** (-2))
  , Op1 "^0.3" False (** 0.3)
  , Op1 "floor" False C.floor
  , Op1 "ceil" False C.ceil
  ]

-- | Operation on MX and the Jacobian it should have, on DM
data JOp = JOp String (MX -> MX) (DM -> DM)

jpool :: [JOp]
jpool =
  [ JOp "sqrt" sqrt (\x -> C.diag (1 / (sqrt x * 2)))
  , JOp "sin" sin (C.diag . cos)
  , JOp "cos" cos (\x -> C.diag (-(sin x)))
  , JOp "tan" tan (\x -> C.diag (1 / cos x ** 2))
  , JOp "arctan" atan (\x -> C.diag (1 / (x ** 2 + 1)))
  , JOp "arcsin" asin (\x -> C.diag (1 / sqrt (1 - x ** 2)))
  , JOp "arccos" acos (\x -> C.diag (-1 / sqrt (1 - x ** 2)))
  , JOp "exp" exp (C.diag . exp)
  , JOp "log" log (\x -> C.diag (1 / x))
  , JOp "x^0" (** 0) (\x -> C.diag (DM.zerosWith (DM.size1 x) (DM.size2 x)))
  , JOp "^1" (** 1) (\x -> C.diag (DM.onesWith (DM.size1 x) (DM.size2 x)))
  , JOp "^-2" (** (-2)) (\x -> C.diag (-2 / x ** 3))
  , JOp "^0.3" (** 0.3) (\x -> C.diag (0.3 / x ** 0.7))
  ]

matrixBinaryPool :: [Op2]
matrixBinaryPool =
  [ Op2 "Matrix+Matrix" (+)
  , Op2 "Matrix-Matrix" (-)
  , Op2 "Matrix*Matrix" (*)
  , Op2 "fmin" C.fmax
  , Op2 "fmax" C.fmin
  , Op2 "mtimes(Matrix,Matrix.T)" (\a b -> C.mtimes a (C.transpose b))
  , Op2 "arctan2" C.atan2
  ]

-- | First output of a numeric evaluation
ev :: Function.Function -> [DM] -> DM
ev f xs = C.apply1 f xs

fun :: String -> [MX] -> [MX] -> Function.Function
fun = Function.new

dm :: [[Double]] -> DM
dm = DM.new

col :: [Double] -> DM
col = DM.new

-- | A DM with the given sparsity and nonzeros
dmsp :: Sparsity -> [Double] -> DM
dmsp sp v = DM.newWith sp (col v)

scalarOf :: DM -> Double
scalarOf d = case DM.nonzeros d of
  [x] -> x
  xs -> error ("not a scalar: " ++ show xs)

jacobianOld :: Function.Function -> Int -> Int -> Function.Function
jacobianOld f i j =
  Function.factory f (Function.name f ++ "_jac") (Function.nameIn f)
    (("jac:" ++ Function.nameOut f !! j ++ ":" ++ Function.nameIn f !! i) : Function.nameOut f)

-- numpy stand-ins on [[Double]], row-major
npT :: [[Double]] -> [[Double]]
npT = transpose

npReshape :: [[Double]] -> Int -> Int -> [[Double]]
npReshape a _ m = chunks (concat a)
  where
    chunks [] = []
    chunks xs = take m xs : chunks (drop m xs)

npScale :: [[Double]] -> Double -> [[Double]]
npScale a s = map (map (* s)) a

npVstack, npHstack :: [[Double]] -> [[Double]] -> [[Double]]
npVstack = (++)
npHstack a b = zipWith (++) a b

len :: [[Double]] -> Int
len = length . concat

checkMXoperations :: (MX -> MX) -> ([[Double]] -> [[Double]]) -> String -> IO ()
checkMXoperations ztf zrf name = do
  x <- MX.symMat"x" 1 3
  let z = C.vcat [x * fromIntegral (i + 1) | i <- [0 .. 7 :: Int]]
      f = fun "f" [x] [ztf z]
      l = [1, 2, 3]
      zr = [[l !! j * fromIntegral (i + 1) | j <- [0 .. 2]] | i <- [0 .. 7 :: Int]]
  checkArrayTol 1e-10 name (ev f [dm [l]]) (dm (zrf zr))

checkMXoperations2 :: (MX -> MX) -> ([[Double]] -> [[Double]]) -> String -> IO ()
checkMXoperations2 ztf zrf name = do
  x <- MX.symVec"x" 3
  let z = C.hcat [x * fromIntegral i | i <- [0 .. 7 :: Int]]
      f = fun "f" [x] [ztf z]
      l = [1, 2, 3]
      zr = [[l !! j * fromIntegral i | j <- [0 .. 2]] | i <- [0 .. 7 :: Int]]
  checkArrayTol 1e-10 name (ev f [col l]) (dm (zrf (npT zr)))

checkMXoperations3 :: (MX -> MX) -> ([[Double]] -> [[Double]]) -> String -> IO ()
checkMXoperations3 ztf zrf name = do
  x <- MX.symVec"x" 3
  let p = C.hcat [x !. (0, 0), x !. (1, 0), x !. (2, 0)]
      z = C.vcat [p * fromIntegral i | i <- [0 .. 7 :: Int]]
      f = fun "f" [x] [ztf z]
      l = [1, 2, 3]
      zr = [[l !! j * fromIntegral i | j <- [0 .. 2]] | i <- [0 .. 7 :: Int]]
  checkArrayTol 1e-10 name (ev f [col l]) (dm (zrf zr))

composeChecks :: ((MX -> MX) -> ([[Double]] -> [[Double]]) -> String -> IO ()) -> String -> IO ()
composeChecks chk what = do
  chk id id what
  chk C.transpose npT ("trans(" ++ what ++ ")")
  chk (C.transpose . C.transpose) id ("trans(trans(" ++ what ++ "))")
  chk (C.vec . C.transpose) (\x -> npReshape x (len x) 1) ("vec(trans(" ++ what ++ "))")
  chk (C.transpose . C.vec) (\x -> npT (npReshape (npT x) (len x) 1)) ("vec(trans(" ++ what ++ "))")
  chk (\x -> C.transpose (C.reshape (C.transpose x) 6 4)) (\x -> npReshape x 4 6) ("reshape(" ++ what ++ ")")
  chk (\x -> C.transpose (C.reshape x 6 4)) (\x -> npReshape (npT x) 4 6) ("reshape(trans(" ++ what ++ "))")
  chk (\x -> C.reshape (C.transpose x) 6 4) (\x -> npT (npReshape x 4 6)) ("trans(reshape(" ++ what ++ "))")

-- | helpers.py numpyEvaluationCheck: f(x0) against a reference
evaluationCheck :: (MX -> MX) -> DM -> MX -> DM -> String -> Maybe (Function.Function -> Function.Function) -> IO ()
evaluationCheck ft ref x x0 name fmod = do
  let f0 = fun "f" [x] [ft x]
      f = maybe f0 ($ f0) fmod
      ins = x0 : replicate (Function.nIn f - 1) (DM.newWith 0 0)
  checkArrayTol 1e-10 name (C.densify (ev f ins)) ref

evaluationPool :: [Op1] -> MX -> DM -> String -> Bool -> IO ()
evaluationPool ops x x0 name excludeNozero =
  forM_ ops $ \(Op1 n nozero op) ->
    when (not (excludeNozero && nozero)) $ evaluationCheck op (op (C.densify x0)) x x0 (name ++ ":" ++ n) Nothing

evaluationPool2 :: [Op2] -> MX -> MX -> DM -> DM -> String -> IO ()
evaluationPool2 ops x y x0 y0 name =
  forM_ ops $ \(Op2 n op) -> do
    let f = fun "f" [x, y] [op x y]
    checkArrayTol 1e-10 (name ++ ":" ++ n) (C.densify (ev f [x0, y0])) (op (C.densify x0) (C.densify y0))

jacobianPool :: MX -> DM -> IO ()
jacobianPool x x0 =
  forM_ jpool $ \(JOp n op ref) ->
    evaluationCheck op (ref (C.densify x0)) x x0 ("jacobian:" ++ n) (Just (\f -> jacobianOld f 0 0))

-- | Sparsity from column offsets and rows
ccs :: Int -> Int -> [Int] -> [Int] -> Sparsity
ccs = Sparsity.fromCcs

spx, spy, spy2 :: Sparsity
spx = ccs 4 3 [0, 2, 2, 3] [1, 2, 1]
spy = ccs 4 3 [0, 2, 2, 3] [0, 2, 3]
spy2 = ccs 4 3 [0, 1, 2, 3] [0, 2, 2]

randSparsity :: Rng -> Int -> Int -> Bool -> IO Sparsity
randSparsity g m n skipMid = do
  ws <- forM [1 .. (n * m) `div` 2] $ \_ -> do
    i <- randIndex g m
    j <- randIndex g n
    return [(i, j) | not skipMid || (i /= m `div` 2 && (n == 1 || j /= n `div` 2))]
  return (C.modify (Sparsity.new m n) $ \sp -> mapM_ (\(i, j) -> Sparsity.addNz sp i j) (concat ws))

randIndex :: Rng -> Int -> IO Int
randIndex g n = do
  d <- randDM g 1 1
  return (floor (abs (scalarOf d) * 1000) `mod` n)

-- | A random matrix on a random pattern, and a symbol with that pattern
gentest :: Rng -> Int -> Int -> Bool -> IO (DM, MX)
gentest g m n skipMid = do
  sp <- randSparsity g m n skipMid
  v <- randDM g (max 1 (Sparsity.nnz sp)) 1
  s <- MX.symSparsity "A" sp
  let d = if Sparsity.nnz sp == 0 then DM.zerosSparsity sp else DM.newWith sp v
  return (d, s)

algebraCheck :: [DM] -> [MX] -> IO ()
algebraCheck [a_, b_, c_, d_, e_, x_] [a, b, c, d, e, x] = do
  let axb = C.mtimes a x + b
      dxe = C.mtimes d x + e
      r = C.mtimes (C.mtimes (C.transpose axb) c) dxe
      f = fun "f" [x, a, b, c, d, e] [r]
      axb_ = C.mtimes a_ x_ + b_
      dxe_ = C.mtimes d_ x_ + e_
      f_ = C.mtimes (C.mtimes (C.transpose axb_) c_) dxe_
      j_ = C.mtimes (C.mtimes (C.transpose dxe_) (C.transpose c_)) a_ + C.mtimes (C.mtimes (C.transpose axb_) c_) d_
  checkArrayTol 1e-10 "evaluation" (ev f [x_, a_, b_, c_, d_, e_]) f_
  forM_ [0, 1 :: Int] $ \w -> do
    let fw = Function.newWith "f" [x, a, b, c, d, e] [r] (Map.fromList [("ad_weight", C.toValue w), ("ad_weight_sp", C.toValue w)])
        jac = jacobianOld fw 0 0
    checkArrayTol 1e-10 "jacobian" (ev jac [x_, a_, b_, c_, d_, e_]) j_
algebraCheck _ _ = error "algebraCheck: six matrices"

tests :: [Test]
tests =
  [ test "MX.MX1" $ do
      x <- MX.symMat"x" 2 3
      assertEqual "size1" 2 (MX.size1 x)
      assertEqual "size2" 3 (MX.size2 x)
  , test "MX.MXvertcat" $ do
      x <- MX.symMat"x" 1 3
      y <- MX.symMat"y" 1 3
      let z = C.vcat [x, y]
      assertEqual "size" (2, 3) (MX.size1 z, MX.size2 z)
  , test "MX.MX_fun1" $ do
      x <- MX.sym "x"
      let f = fun "f" [x] [2 * x]
      assertEqual "n_in" 1 (Function.nIn f)
      assertEqual "n_out" 1 (Function.nOut f)
      let yt = DM.nonzeros (ev f [3])
      assertEqual "length" 1 (length yt)
      assertNear "value" 1e-10 6 (head yt)
  , test "MX.MXfunction2" $ do
      x <- MX.sym "x"
      y <- MX.sym "y"
      let f = fun "f" [x, y] [x + y, y * x]
      assertEqual "n_in" 2 (Function.nIn f)
      assertEqual "n_out" 2 (Function.nOut f)
      let [z1, z2] = C.apply f [3, 7 :: DM]
      checkList "x+y" 1e-10 [10] z1
      checkList "y*x" 1e-10 [21] z2
  , test "MX.MXfunction3" $ do
      xy <- MX.symVec"xy" 2
      let f = fun "f" [xy] [xy ! 0 + xy ! 1, xy ! 0 * xy ! 1]
      let [z1, z2] = C.apply f [col [3, 7]]
      checkList "sum" 1e-10 [10] z1
      checkList "product" 1e-10 [21] z2
  , test "MX.MXfunction3b" $ do
      xy <- MX.symMat"xy" 1 2
      let f = fun "f" [xy] [xy !. (0, 0) + xy !. (0, 1), xy !. (0, 0) * xy !. (0, 1)]
          [z1, z2] = C.apply f [dm [[3, 7]]]
      assertEqual "shape" [[10]] (fullDM z1)
      assertEqual "shape" [[21]] (fullDM z2)
  , test "MX.MXfunction4" $ do
      xy <- MX.symVec"xy" 2
      let f = fun "f" [xy] [C.vcat [xy ! 0 + xy ! 1, xy ! 0 * xy ! 1]]
      checkArray (ev f [col [3, 7]]) (col [10, 21])
  , test "MX.MXfunction5" $ do
      xy <- MX.symVec"xy" 2
      let f = fun "f" [xy] [C.hcat [xy ! 0 + xy ! 1, xy ! 0 * xy ! 1]]
      checkArray (ev f [col [3, 7]]) (dm [[10, 21]])
  , test "MX.which_depends_empty" $ do
      xs <- SX.sym "x"
      xm <- MX.sym "x"
      let es = SX.newWith 0 1
          em = MX.newWith 0 1
      forM_ [True, False] $ \tr -> forM_ [0 .. 2] $ \i -> do
        let n1 = C.whichDependsWith xs es i tr
            n2 = C.whichDependsWith es xs i tr
            n3 = C.whichDependsWith xm em i tr
            n4 = C.whichDependsWith em xm i tr
        assertEqual "sx count" (if tr then 1 else 0) (length n1)
        assertBool "sx none" (not (or n1))
        assertEqual "sx count'" (if tr then 0 else 1) (length n2)
        assertBool "sx none'" (not (or n2))
        assertEqual "sx empty" 0 (length (C.whichDependsWith es es i tr))
        assertEqual "mx count" (if tr then 1 else 0) (length n3)
        assertBool "mx none" (not (or n3))
        assertEqual "mx count'" (if tr then 0 else 1) (length n4)
        assertBool "mx none'" (not (or n4))
        assertEqual "mx empty" 0 (length (C.whichDependsWith em em i tr))
  , test "MX.issue83" $ do
      x <- MX.sym "x"
      y <- MX.sym "y"
      let f = fun "f" [x, y] [x + y]
          fc = C.apply1 f [3, y]
          g = fun "g" [y] [fc]
      assertNear "g(7)" 1e-10 10 (scalarOf (ev g [7]))
      let fc2 = C.apply1 f [x, 7]
          g2 = fun "g" [x] [fc2]
      assertNear "g(3)" 1e-10 10 (scalarOf (ev g2 [3]))
  , test "MX.identitySX" $ do
      x <- SX.sym "x"
      let f = Function.new "f" [x] [x]
      assertNear "identity" 1e-10 3 (scalarOf (ev f [3]))
  , test "MX.identityMX" $ do
      x <- MX.sym "x"
      assertNear "identity" 1e-10 3 (scalarOf (ev (fun "f" [x] [x]) [3]))
  , test "MX.MXorder" $ do
      x <- MX.symMat"x" 2 3
      let f = fun "f" [x] [x + x]
          l = [1, 2, 3, 4, 5, 6]
          zt = fullDM (ev f [dmsp (Function.sparsityIn f 0) l])
      assertEqual "rows" 2 (length zt)
      forM_ [(i, j) | i <- [0, 1], j <- [0 .. 2]] $ \(i, j) ->
        assertNear "entry" 1e-10 (2 * l !! (i + 2 * j)) (zt !! i !! j)
  , test "MX.trans" $ do
      let b = C.transpose (MX.newWith 0 1)
      assertEqual "size" (1, 0) (MX.size1 b, MX.size2 b)
  , test "MX.MXtrans" $ do
      x <- MX.symMat"x" 2 3
      let z = C.transpose x
          f = fun "f" [x] [z]
          l = [1, 2, 3, 4, 5, 6]
          ztr = fullDM (ev f [dmsp (Function.sparsityIn f 0) l])
      assertEqual "size" (3, 2) (MX.size1 z, MX.size2 z)
      forM_ [(i, j) | i <- [0, 1], j <- [0 .. 2]] $ \(i, j) ->
        assertNear "entry" 1e-10 (l !! (i + 2 * j)) (ztr !! j !! i)
  , test "MX.MXvec" $ do
      let u = dm [[10 * fromIntegral j + fromIntegral i | i <- [0 .. 2 :: Int]] | j <- [0 .. 3 :: Int]]
      uu <- MX.symSparsity "u" (DM.sparsity u)
      let f = fun "f" [uu] [C.vec uu]
      checkArrayTol 1e-10 "vec" (C.vec u) (ev f [u])
  , test "MX.MXreshape" $ do
      x <- MX.symMat"x" 2 3
      let z = C.reshape x 1 6
          f = fun "f" [x] [z]
          l = [1, 2, 3, 4, 5, 6]
      assertEqual "size" (1, 6) (MX.size1 z, MX.size2 z)
      checkArray (ev f [dmsp (Function.sparsityIn f 0) l]) (dm [l])
  , test "MX.sparsity_cast" $ do
      g <- newRng 1
      let spSource = DM.sparsity (C.sparsify (dm [[1, 0, 1], [0, 0, 1], [1, 0, 0]]))
          sp = DM.sparsity (C.sparsify (dm [[1, 0, 1], [1, 0, 1]]))
      x <- MX.symSparsity "x" spSource
      xsx <- SX.symSparsity "x" spSource
      assertThrows "mismatch" (return $! (C.reshapeSparsity x sp :: MX))
      assertThrows "Mismatching" (return $! (C.sparsityCast x (C.hcat [sp, sp]) :: MX))
      let y = C.sparsityCast x sp :: MX
          ysx = C.sparsityCast xsx sp :: SX
          fsx = Function.new "fsx" [xsx] [ysx]
          f = fun "f" [x] [y]
          inp = dm [[1, 0, 2], [0, 0, 3], [4, 0, 0]]
      checkFunction g f fsx [inp]
      checkArray (ev fsx [inp]) (dm [[1, 0, 2], [4, 0, 3]])
      y2 <- MX.symVec"y" 2
      let sp2 = DM.sparsity (C.sparsify (dm [[1, 0], [0, 1]]))
      _ <- return $! (C.vec (C.sparsityCast y2 sp2 :: MX) :: MX)
      ok
  , test "MX.MXcompose" $ composeChecks checkMXoperations "vertcat"
  , test "MX.MXcompose2" $ composeChecks checkMXoperations2 "horzcat"
  , test "MX.MXcompose3" $ composeChecks checkMXoperations3 "snippet"
  , test "MX.MXcompose4" $ do
      checkMXoperations (\x -> C.vcat [x]) id "vertcat(*vertcat)"
      checkMXoperations (\x -> C.vcat [x, x * 2]) (\x -> npVstack x (npScale x 2)) "vertcat(*vertcat,vertcat)"
      checkMXoperations (\x -> C.hcat [x]) id "horzcat(*vertcat)"
      checkMXoperations (\x -> C.hcat [x, x * 2]) (\x -> npHstack x (npScale x 2)) "horzcat(*vertcat,vertcat)"
      checkMXoperations2 (\x -> C.vcat [x]) id "vertcat(*horzcat)"
      checkMXoperations2 (\x -> C.vcat [x, x * 2]) (\x -> npVstack x (npScale x 2)) "vertcat(*horzcat,horzcat)"
      checkMXoperations2 (\x -> C.hcat [x]) id "horzcat(*horzcat)"
      checkMXoperations2 (\x -> C.hcat [x, x * 2]) (\x -> npHstack x (npScale x 2)) "horzcat(*horzcat,horzcat)"
      checkMXoperations3 (\x -> C.vcat [x]) id "vertcat(*snippet)"
      checkMXoperations3 (\x -> C.vcat [x, x * 2]) (\x -> npVstack x (npScale x 2)) "vertcat(*snippet,snippet)"
      checkMXoperations3 (\x -> C.hcat [x]) id "horzcat(*snippet)"
      checkMXoperations3 (\x -> C.hcat [x, x * 2]) (\x -> npHstack x (npScale x 2)) "horzcat(*snippet,snippet)"
  , test "MX.MXslicing" $ do
      x <- MX.symMat"x" 3 2
      let x0 = dm [[0.738, 0.2], [0.1, 0.39], [0.99, 0.999999]]
      -- Each check: the MX slice and the same slice of the DM reference
      let slices =
            [ Slc "x[1,0]" (\a -> a !. (1, 0))
            , Slc "x[0,1]" (\a -> a !. (0, 1))
            , Slc "x[0,-1]" (\a -> a !. (0, -1))
            , Slc "x[:,0]" (\a -> a !. (all_, 0))
            , Slc "x[:,1]" (\a -> a !. (all_, 1))
            , Slc "x[1,:]" (\a -> a !. (1, all_))
            , Slc "x[0,:]" (\a -> a !. (0, all_))
            , Slc "x[-1,:]" (\a -> a !. (-1, all_))
            , Slc "x[:,-2]" (\a -> a !. (all_, -2))
            , Slc "x[0:-2,0:-1]" (\a -> a !. (range 0 (-2), range 0 (-1)))
            , Slc "x[0:2,0:2]" (\a -> a !. (range 0 2, range 0 2))
            , Slc "x[[0,1],0:2]" (\a -> a !. (list [0, 1], range 0 2))
            , Slc "x[[0,2,3]]" (\a -> C.nz a (list [0, 2, 3]))
            , Slc "x[1]" (\a -> C.nz a 1)
            , Slc "x[-1]" (\a -> C.nz a (-1))
            ]
      forM_ slices $ \(Slc name s) -> evaluationCheck s (s x0) x x0 name Nothing
      xs <- MX.symSparsity "X" spx
      -- C# skips this half as a known bug (nonzeros as a column); here the input has the pattern
      let sx0 = dmsp spx [0.738, 0.39, 0.99]
          d0 = C.densify (dmsp spx [0.738, 0.39, 0.99])
      forM_ (take 12 slices) $ \(Slc name s) -> evaluationCheck s (C.densify (s d0)) xs sx0 ("sparse " ++ name) Nothing
  , test "MX.mx_in" $ do
      x <- MX.symMat"x" 2 3
      let f = fun "f" [x] [3 * x]
          xIn = Function.mxIn f
          xOut = C.apply f xIn
          g = fun "g" [head xIn] [6 * head xOut]
          n = [1, 2, 3, 4, 5, 6]
      checkArrayTol 1e-10 "slicing(trans)" (ev g [dmsp (Function.sparsityIn g 0) n]) (6 * ev f [dmsp (Function.sparsityIn f 0) n])
  , test "MX.scalarMX" $ do
      x <- MX.sym "x"
      evaluationPool pool x 0.738 "scalarMX" False
  , test "MX.MXJacobian" $ do
      x <- MX.sym "x"
      jacobianPool x (dm [[0.738]])
  , test "MX.MXJacobians" $ do
      x <- MX.symVec"x" 3
      jacobianPool x (col [0.738, 0.9, 0.3])
  , test "MX.MXbinary" $ do
      x <- MX.symMat"x" 3 2
      y <- MX.symMat"x" 3 2
      evaluationPool2 matrixBinaryPool x y (dm [[0.738, 0.2], [0.1, 0.39], [0.99, 0.999999]]) (dm [[1.738, 0.6], [0.7, 12], [0, -6]]) "MX"
  , test "MX.MXSparse" $ do
      x <- MX.symSparsity "x" spx
      evaluationPool pool x (dmsp spx [0.738, 0.1, 0.99]) "MX" True
  , test "MX.MXbinarySparse" $ do
      xx <- MX.symSparsity "x" spx
      yy <- MX.symSparsity "y" spy
      evaluationPool2 matrixBinaryPool xx yy (dmsp spx [0.738, 0.1, 0.99]) (dmsp spy [1.738, 0.7, -6]) "MX"
  , test "MX.symbolcheck" $ do
      x <- MX.sym "x"
      assertThrows "" (return $! fun "f" [MX.new (0 :: Double)] [x])
  , test "MX.unite" $ do
      g <- newRng 1
      xn <- randDM g 3 4
      y <- MX.symMat"x" 3 4
      let f = fun "f" [y] [C.unite (MX.newWith 3 4) y]
      checkArray (ev f [xn]) xn
      nxv <- randDM g 3 1
      nyv <- randDM g 3 1
      let nx = dmsp spx (DM.nonzeros nxv)
          ny = dmsp spy2 (DM.nonzeros nyv)
      xs <- MX.symSparsity "x" spx
      ys <- MX.symSparsity "y" spy2
      let f2 = fun "f" [xs, ys] [C.unite xs ys]
      checkArray (ev f2 [nx, ny]) (C.densify nx + C.densify ny)
  , test "MX.imatrix_index" $ do
      xx <- MX.symMat"x" 2 2
      let y = MX.getNz xx [[0, 2], [1, 1], [3, 3 :: Int]]
          f = fun "f" [xx] [y]
          inp = dmsp (Function.sparsityIn f 0) [1, 2, 3, 4]
      checkArray (ev f [inp]) (dm [[1, 3], [2, 2], [4, 4]])
      let y2 = C.modify (xx !. (all_, all_)) $ \m -> MX.setNz m (MX.new (dm [[9, 8]])) [[0, 2 :: Int]]
          f2 = fun "f" [xx] [y2]
      checkArray (ev f2 [inp]) (dm [[9, 8], [2, 4]])
  , test "MX.subsass" $ do
      g <- newRng 1
      x <- MX.symMat"X" 3 4
      xn <- randDM g 3 4
      let cols = [2, 4, 6, 7]
          xs = fullDM xn
          r = [[ maybe 0 id (lookup (i, j) [((1 + a, cols !! b), xs !! a !! b) | a <- [0 .. 2], b <- [0 .. 3]]) | j <- [0 .. 7]] | i <- [0 .. 6]]
          y = C.modify (MX.zerosWith 7 8) $ \m -> MX.setWith m x (range 1 4) (list cols)
      checkArray (ev (fun "fy" [x] [y]) [xn]) (dm r)
      let y' = C.modify (MX.newWith 7 8) $ \m -> MX.setWith m x (range 1 4) (list cols)
      checkArray (ev (fun "fy" [x] [y']) [xn]) (dm r)
      let s = MX.sparsity y'
          rows = Sparsity.row s
          colsOf = Sparsity.getCol s
          kl = [2, 4, 5, 8]
          r2 = [[if (i, j) `elem` [(rows !! k, colsOf !! k) | k <- kl] then 1 else r !! i !! j | j <- [0 .. 7]] | i <- [0 .. 6]]
          y2 = C.modify y' $ \m -> MX.setNz m 1 (list kl)
      checkArray (ev (fun "fy" [x] [y2]) [xn]) (dm r2)
  , test "MX.erase" $ do
      y <- MX.symMat"Y" 7 8
      let z = C.modify (y * 2) $ \m -> MX.erase m [1, 2, 3] [2, 4, 6, 7]
          f = fun "f" [y] [z]
          out = ev f [DM.onesWith 7 8]
      assertBool "erased (1,2)" (fullDM out !! 1 !! 2 == 0)
      assertBool "kept (0,0)" (fullDM out !! 0 !! 0 == 2)
  , test "MX.MXalgebraDense" $ do
      g <- newRng 1
      let (n, m) = (3, 4)
      ds <- sequence [randDM g m n, randDM g m 1, randDM g m m, randDM g m n, randDM g m 1, randDM g n 1]
      ss <- sequence [MX.symMat"A" m n, MX.symVec"b" m, MX.symMat"C" m m, MX.symMat"D" m n, MX.symVec"e" m, MX.symVec"x" n]
      algebraCheck ds ss
  , test "MX.MXalgebraSparse" $ sparseAlgebra 3 4 False
  , test "MX.MXalgebraSparseSparse" $ sparseAlgebra 8 10 True
  , test "MX.chaining" $ do
      x <- SX.sym "x"
      let f = Function.new "f" [x] [x ** 3]
          j = jacobianOld f 0 0
      xx <- MX.sym "X"
      let ff = fun "F" [xx] (C.apply j [xx])
      checkList "dx^3" 1e-10 [3 * 1.7 * 1.7] (ev ff [1.7])
  , test "MX.issue107" $ do
      x <- MX.sym "x"
      y <- MX.sym "y"
      let z = x + y
      assertBool "x symbolic" (MX.isSymbolic x)
      assertBool "z not symbolic" (not (MX.isSymbolic z))
  , test "MX.MXd_trivial" $ do
      xx <- MX.symVec"X" 10
      v <- MX.sym "V"
      let j = C.jacobian xx xx
          g0 e = ev (fun "g" [] [e]) []
      assertEqual "nnz" 10 (MX.nnz j)
      assertEqual "size" (10, 10) (MX.size1 j, MX.size2 j)
      checkArray (g0 j) (DM.eye 10)
      checkArray (g0 (C.jacobian (MX.eye 3) xx)) (DM.zerosWith 9 10)
      checkArray (g0 (C.jacobian xx v)) (DM.zerosWith 10 1)
      checkArray (g0 (C.jacobian (MX.eye 3) v)) (DM.zerosWith 9 1)
  , test "MX.MXd_substractionl" $ do
      v <- MX.sym "V"
      xx <- MX.sym "X"
      let g0 e = ev (fun "g" [] [e]) []
      checkArray (g0 (C.jacobian (xx - v) xx)) 1
      checkArray (g0 (C.jacobian (xx - v) v)) (-1)
      checkArray (g0 (C.jacobian (v - xx) xx)) (-1)
      checkArray (g0 (C.jacobian (v - xx) v)) 1
  , test "MX.MXd_mapping" $ do
      xx <- MX.symVec"X" 3
      yy <- MX.symVec"Y" 2
      let j1 = C.jacobian (C.vcat [xx, yy]) xx
          j2 = C.jacobian (C.vcat [xx, yy]) yy
      checkArray (DM.onesSparsity (MX.sparsity j1)) (C.vcat [DM.eye 3, DM.zerosWith 2 3])
      checkArray (DM.onesSparsity (MX.sparsity j2)) (C.vcat [DM.zerosWith 3 2, DM.eye 2])
  , test "MX.null" $ do
      x <- MX.sym "x"
      let e = MX.newWith 0 0
          f = fun "f" [x] [x ** 2, e]
      assertEqual "size1_out" 0 (Function.size1Out f 1)
      assertEqual "size2_out" 0 (Function.size2Out f 1)
      _ <- return $! length (C.apply f [0 :: DM])
      let f2 = fun "f" [x, e] [x ** 2, e]
      assertEqual "size1_out" 0 (Function.size1Out f2 1)
      _ <- return $! length (C.apply f2 [0, 0 :: DM])
      let r = C.apply f2 [x, e]
      assertBool "empty" (MX.isEmptyWith (r !! 1) True)
      let r2 = C.apply f2 [e, e]
      assertBool "empty" (MX.isEmptyWith (r2 !! 1) True)
  , test "MX.issue184" $ do
      x <- MX.symVec"x" 3
      assertEqual "nnz" 0 (MX.nnz (x ! range 0 0))
  , test "MX.indexingOutOfBounds" $ do
      let y = DM.zerosWith 4 5
          bad a = assertThrows "" (return $! DM.nnz a)
      bad (y !. (12, 0))
      bad (y !. (12, 12))
      bad (y !. (0, 12))
      bad (y !. (12, all_))
      bad (y !. (range 12 15, 0))
      bad (y !. (all_, 12))
      bad (y !. (0, range 12 15))
      _ <- return $! DM.nnz (y !. (-1, 2))
      bad (y !. (-12, 2))
      _ <- return $! DM.nnz (y !. (range (-3) (-1), 2))
      bad (y !. (range (-12) (-9), 2))
      let setBad i j = assertThrows "" (return $! DM.nnz (C.modify y (\m -> C.writeAt2 m i j 0)))
      setBad 12 0
      setBad 0 12
      setBad (-12) 2
      _ <- return $! DM.nnz (C.modify y (\m -> C.writeAt2 m (-1) 2 0))
      ok
  , test "MX.indexinglimits" $ do
      y <- MX.symVec"y" 3
      a <- MX.sym "a"
      assertThrows "" (return $! MX.nnz (MX.get y (list [0, 5])))
      assertThrows "" (return $! MX.nnz (C.modify y (\m -> MX.set m a (list [0, 5]))))
      _ <- return $! MX.nnz (MX.get y (list [0, 2]))
      _ <- return $! MX.nnz (C.modify y (\m -> MX.set m a (list [0, 2])))
      ok
  , test "MX.mtimes" $ do
      let a = MX.new (DM.onesWith 4 3)
          b = MX.new (DM.onesWith 3 8)
          c = MX.new (DM.onesWith 8 7)
      assertThrows "" (return $! MX.nnz (C.mtimesList ([] :: [MX]) :: MX))
      let d1 = C.mtimesList [a] :: MX
          d2 = C.mtimesList [a, b] :: MX
          d3 = C.mtimesList [a, b, c] :: MX
      assertEqual "1" (4, 3) (MX.size1 d1, MX.size2 d1)
      assertEqual "2" (4, 8) (MX.size1 d2, MX.size2 d2)
      assertEqual "3" (4, 7) (MX.size1 d3, MX.size2 d3)
  -- test_truth, test_MXbool: dropped, Python/C# truth value of a matrix; Haskell has no implicit Bool
  , test "MX.MXineq" $ do
      x <- MX.sym "x"
      y <- MX.sym "y"
      let f = fun "f" [x, y] [x C..<= y, x C..< y, x C..>= y, x C..> y]
          [le, lt, ge, gt] = map scalarOf (C.apply f [3, 3 :: DM])
      assertEqual "le,lt,ge,gt" [1, 0, 1, 0] [le, lt, ge, gt]
  , test "MX.if_else_zero" $ do
      x <- MX.sym "x"
      let y = C.ifElse (x C..> 0) x (0 :: MX) :: MX
          f = fun "f" [x] [y]
      checkList "positive" 1e-10 [3] (ev f [3])
      checkList "negative" 1e-10 [0] (ev f [-3])
  , test "MX.if_else" $ do
      c <- MX.sym "c"
      x <- MX.sym "x"
      y <- MX.sym "y"
      forM_ [False, True] $ \sc -> do
        let f = fun "f" [c, x, y] [C.ifElseWith c x y sc :: MX]
        checkList "true" 1e-10 [2] (ev f [1, 2, 3])
        checkList "false" 1e-10 [3] (ev f [0, 2, 3])
  , test "MX.reshape" $ do
      x <- MX.symMat"x" 4 6
      let z = C.reshape x 3 8 :: MX
      assertEqual "size" (3, 8) (MX.size1 z, MX.size2 z)
      let inp = DM.new [[fromIntegral (i + 4 * j) :: Double | j <- [0 .. 5 :: Int]] | i <- [0 .. 3 :: Int]]
      checkArray (ev (fun "f" [x] [z]) [inp]) (C.reshape inp 3 8)
  , test "MX.vertcat" $ do
      x <- MX.symVec"x" 2
      y <- MX.symVec"y" 3
      let z = C.vcat [x, y]
      assertEqual "size" (5, 1) (MX.size1 z, MX.size2 z)
      checkArray (ev (fun "f" [x, y] [z]) [col [1, 2], col [3, 4, 5]]) (col [1, 2, 3, 4, 5])
  , test "MX.blockcat" $ do
      x <- MX.sym "x"
      let y = C.blockcat [[x, 2 * x], [3 * x, 4 * x]] :: MX
          f = fun "f" [x] [y]
      checkArray (ev f [3]) (dm [[3, 6], [9, 12]])
  , test "MX.veccats" $ do
      x <- MX.symMat"x" 2 2
      y <- MX.symVec"y" 2
      let z = C.vvcat [x, y] :: MX
      assertEqual "size" (6, 1) (MX.size1 z, MX.size2 z)
  , test "MX.is_regular" $ do
      assertBool "regular" (MX.isRegular (MX.new (dm [[1, 2]])))
      assertBool "nan not regular" (not (MX.isRegular (MX.new (dm [[0 / 0, 2]]))))
  , test "MX.diagcat" $ do
      x <- MX.symMat"x" 2 2
      y <- MX.symMat"y" 1 3
      let z = C.dcat [x, y] :: MX
      assertEqual "size" (3, 5) (MX.size1 z, MX.size2 z)
      let f = fun "f" [x, y] [z]
      checkArray (ev f [dm [[1, 2], [3, 4]], dm [[5, 6, 7]]]) (dm [[1, 2, 0, 0, 0], [3, 4, 0, 0, 0], [0, 0, 5, 6, 7]])
  , test "MX.tril2symm" $ do
      x <- MX.symSparsity "x" (Sparsity.lower 3)
      let f = fun "f" [x] [C.tril2symm x :: MX]
          inp = dmsp (Sparsity.lower 3) [1, 2, 3, 4, 5, 6]
      checkArray (ev f [inp]) (dm [[1, 2, 3], [2, 4, 5], [3, 5, 6]])
  , test "MX.symvar" $ do
      x <- MX.sym "x"
      y <- MX.sym "y"
      let vs = C.symvar (x * 2 + y * x) :: [MX]
      assertEqual "count" 2 (length vs)
  , test "MX.vertcat_empty" $ do
      let a = C.vcat [MX.newWith 0 0, MX.newWith 0 0] :: MX
      assertEqual "size" (0, 0) (MX.size1 a, MX.size2 a)
      x <- MX.symMat"x" 2 3
      let b = C.vcat [MX.newWith 0 3, x] :: MX
      assertEqual "size" (2, 3) (MX.size1 b, MX.size2 b)
  , test "MX.jacobian_empty" $ do
      x <- MX.symVec"x" 3
      let j = C.jacobian (MX.newWith 0 1) x
      assertEqual "size" (0, 3) (MX.size1 j, MX.size2 j)
  , test "MX.vertsplit" $ do
      x <- MX.symMat"x" 5 2
      let ps = C.vertsplitWith x [0, 2, 5] :: [MX]
      assertEqual "parts" 2 (length ps)
      assertEqual "sizes" [2, 3] (map MX.size1 ps)
      let f = fun "f" [x] ps
          inp = DM.new [[fromIntegral (i * 2 + j) :: Double | j <- [0, 1 :: Int]] | i <- [0 .. 4 :: Int]]
      checkArray (C.apply f [inp] !! 1) (inp !. (range 2 5, all_))
      assertThrows "" (return $! length (C.vertsplitWith x [0, 2, 4] :: [MX]))
  , test "MX.horzsplit" $ do
      x <- MX.symMat"x" 2 5
      let ps = C.horzsplitWith x [0, 2, 5] :: [MX]
      assertEqual "sizes" [2, 3] (map MX.size2 ps)
  , test "MX.blocksplit" $ do
      x <- MX.symMat"x" 4 4
      let ps = C.blocksplitWith x [0, 2, 4] [0, 1, 4] :: [[MX]]
      assertEqual "shape" (2, 2) (length ps, length (head ps))
      assertEqual "block (1,1)" (2, 3) (MX.size1 (ps !! 1 !! 1), MX.size2 (ps !! 1 !! 1))
  , test "MX.is_one_etc" $ do
      assertBool "one" (MX.isOne (MX.new (1 :: Double)))
      assertBool "zero" (MX.isZero (MX.new (0 :: Double)))
      assertBool "minus one" (MX.isMinusOne (MX.new (-1 :: Double)))
      x <- MX.sym "x"
      assertBool "symbol not constant" (not (MX.isConstant x))
      assertBool "constant" (MX.isConstant (MX.new (3 :: Double)))
  , test "MX.MXConstant" $ do
      let c = MX.new (dm [[1, 2], [3, 4]])
          f = fun "f" [] [c * 2]
      checkArray (ev f []) (dm [[2, 4], [6, 8]])
  , test "MX.graph_substitute" $ do
      x <- MX.sym "x"
      y <- MX.sym "y"
      let e = sin x * x
          e2 = C.graphSubstitute e [x] [y]
          f = fun "f" [y] [e2]
      checkList "substituted" 1e-10 [sin 2 * 2] (ev f [2])
  , test "MX.matrix_expand" $ do
      x <- MX.symVec"x" 2
      let g = fun "g" [x] [2 * x]
          e = C.apply1 g [x * 3]
          ee = C.matrixExpand e
          f = fun "f" [x] [ee]
      checkArray (ev f [col [1, 2]]) (col [6, 12])
  , test "MX.kron" $ do
      a <- MX.symMat"a" 2 2
      b <- MX.symMat"b" 1 2
      let f = fun "f" [a, b] [C.kron a b :: MX]
          av = dm [[1, 2], [3, 4]]
          bv = dm [[5, 6]]
      checkArray (ev f [av, bv]) (C.kron av bv)
  , test "MX.project" $ do
      x <- MX.symMat"x" 2 2
      let sp = Sparsity.lower 2
          f = fun "f" [x] [C.project x sp :: MX]
      checkArray (ev f [dm [[1, 2], [3, 4]]]) (dm [[1, 0], [3, 4]])
  , test "MX.mul_zero_wrong" $ do
      x <- MX.symMat"x" 2 3
      y <- MX.symMat"y" 2 3
      assertThrows "" (return $! MX.nnz (C.mtimes x y :: MX))
  -- test_mtimes_blas_plugin, test_l1_blas_plugin, codegen checks: dropped here (RUN_SLOW, gcc, plugin loading)
  , test "MX.simplifications" $ do
      x <- MX.sym "x"
      assertBool "x-x is zero" (MX.isZero (x - x))
      assertBool "x*0 is zero" (MX.isZero (x * 0))
  ]

sparseAlgebra :: Int -> Int -> Bool -> IO ()
sparseAlgebra n m skipMid = do
  g <- newRng 3
  (a_, a) <- gentest g m n skipMid
  (b_, b) <- gentest g m 1 skipMid
  (c_, c) <- gentest g m m skipMid
  (d_, d) <- gentest g m n skipMid
  (e_, e) <- gentest g m 1 skipMid
  x0 <- randDM g n 1
  x <- MX.symVec"x" n
  algebraCheck [a_, b_, c_, d_, e_, x0] [a, b, c, d, e, x]
