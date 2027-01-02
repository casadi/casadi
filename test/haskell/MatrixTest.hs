-- | Port of test/dotnet/MatrixTest.cs (test/python/matrix.py)
module MatrixTest (tests) where

import CasadiTest
import qualified Casadi as C
import qualified Casadi.DM as DM
import qualified Casadi.SX as SX
import qualified Casadi.MX as MX
import qualified Casadi.Function as Function
import qualified Casadi.Sparsity as Sparsity
import qualified Casadi.GlobalOptions as GlobalOptions
import Casadi (DM, SX, MX, Sparsity, (!), (!.), all_, ix, list)
import Control.Exception (evaluate)
import Control.Monad (forM, forM_, when)
import Data.IORef
import Data.List (permutations, transpose)
import qualified Data.Map.Strict as Map
import System.Directory (getTemporaryDirectory, removeFile, createDirectoryIfMissing)

-- Helpers

dm :: [[Double]] -> DM
dm = DM.new

col :: [Double] -> DM
col = DM.new

row :: [Double] -> DM
row = DM.t . col

dims :: DM -> (Int, Int)
dims x = (DM.size1 x, DM.size2 x)

-- | A copy of x with entry (i, j) set
set2 :: Int -> Int -> Double -> DM -> DM
set2 i j v x = C.modify x $ \m -> C.writeAt2 m (ix i) (ix j) (DM.new v)

-- | A copy of x with the entries set
setMany :: [(Int, Int, Double)] -> DM -> DM
setMany es x = C.modify x $ \m -> forM_ es $ \(i, j, v) -> C.writeAt2 m (ix i) (ix j) (DM.new v)

-- | 0, 1, 2, ... in the nonzeros of sp
rangeDM :: Sparsity -> DM
rangeDM sp = DM.newWith sp (col [0 .. fromIntegral (Sparsity.nnz sp) - 1])

throws :: IO a -> IO ()
throws = assertThrows ""

pureThrows :: a -> IO ()
pureThrows x = throws (return $! x)

-- | Determinant by Gaussian elimination with partial pivoting (numpy.linalg.det)
npDet :: [[Double]] -> Double
npDet [] = 1
npDet a =
  let (p, prow) = foldr1 (\x y -> if abs (head (snd x)) >= abs (head (snd y)) then x else y) (zip [0 :: Int ..] a)
      rest = [r | (k, r) <- zip [0 ..] a, k /= p]
      sign = if even p then 1 else -1
      pv = head prow
  in if pv == 0 then 0 else sign * pv * npDet [zipWith (\x y -> y - x * head r / pv) (tail prow) (tail r) | r <- rest]

-- | Solution of A X = B by Gaussian elimination (numpy.linalg.solve)
npSolve :: [[Double]] -> [[Double]] -> [[Double]]
npSolve a b = backsub (elim (zipWith (++) a b))
  where
    elim [] = []
    elim rows =
      let (p, prow) = foldr1 (\x y -> if abs (head (snd x)) >= abs (head (snd y)) then x else y) (zip [0 :: Int ..] rows)
          rest = [r | (k, r) <- zip [0 ..] rows, k /= p]
      in prow : elim [tail (zipWith (\x y -> y - x * head r / head prow) prow r) | r <- rest]
    -- row k of the eliminated system: pivot, the remaining coefficients, the right-hand sides
    backsub [] = []
    backsub (r : rs) =
      let xs = backsub rs
          coeffs = take (length rs) (tail r)
          rhs = drop (length rs + 1) r
      in [(bv - sum (zipWith (*) coeffs (map (!! j) xs))) / head r | (j, bv) <- zip [0 ..] rhs] : xs

npKron :: [[Double]] -> [[Double]] -> [[Double]]
npKron a b = [concat [map (x *) rb | x <- ra] | ra <- a, rb <- b]

npCumsum :: [[Double]] -> Int -> [[Double]]
npCumsum a 0 = transpose (map (scanl1 (+)) (transpose a))
npCumsum a _ = map (scanl1 (+)) a

-- | Python list slice a[start:stop:step]; minBound/maxBound for omitted bounds
pySlice :: [Double] -> Int -> Int -> Int -> [Double]
pySlice a start stop step =
  let n = length a
      (s, e)
        | step > 0 =
            ( if start == minBound then 0 else if start < 0 then max 0 (start + n) else min start n
            , if stop == maxBound then n else if stop < 0 then max 0 (stop + n) else min stop n )
        | otherwise =
            ( if start == minBound then n - 1 else if start < 0 then max (-1) (start + n) else min start (n - 1)
            , if stop == maxBound then -1 else if stop < 0 then max (-1) (stop + n) else min stop (n - 1) )
      idxs = takeWhile (\i -> if step > 0 then i < e else i > e) (iterate (+ step) s)
  in map (a !!) idxs

npLinspace :: Double -> Double -> Int -> [Double]
npLinspace a b n =
  let step = (b - a) / fromIntegral (n - 1)
      r = [if step == 0 then fromIntegral i / fromIntegral (n - 1) * (b - a) + a else fromIntegral i * step + a | i <- [0 .. n - 1]]
  in if n > 1 then init r ++ [b] else r

-- | A seeded permutation of 0..n-1 (Fisher-Yates on a small LCG)
permutationOf :: Int -> Int -> [Int]
permutationOf seed n = go (n - 1) [0 .. n - 1] seed
  where
    go 0 p _ = p
    go i p s =
      let s' = (s * 1103515245 + 12345) `mod` 2147483648
          j = s' `mod` (i + 1)
          pi_ = p !! i
          pj = p !! j
          p' = [if k == i then pj else if k == j then pi_ else x | (k, x) <- zip [0 ..] p]
      in go (i - 1) p' s'

-- | Uniform values in [0, 1) from a small LCG
uniforms :: Int -> Int -> [Double]
uniforms seed n = take n (map (\s -> fromIntegral (s `mod` 1000003) / 1000003) (tail (iterate (\s -> (s * 1103515245 + 12345) `mod` 2147483648) seed)))

tests :: [Test]
tests =
  [ test "Matrix.test_constructorlol" $ do
      let a = dm [[1, 2, 3], [4, 5, 6], [7, 8, 9]]
          b = setMany [(i, j, fromIntegral (3 * i + j + 1)) | i <- [0 .. 2], j <- [0 .. 2]] (DM.newWith 3 3)
      checkArray a b
  , test "Matrix.test_sum" $ do
      let d = dm [[1, 2, 3], [4, 5, 6], [7, 8, 9]]
      checkArray (C.sum1 d) (dm [[12, 15, 18]])
      checkArray (C.sum2 d) (col [6, 15, 24])
  , test "Matrix.test_inv" $ do
      let a = dm [[1, 2], [1, 3]]
      checkArray (C.mtimes (C.inv a) a) (DM.eye 2)
  , test "Matrix.test_trans" $ assertEqual "shape" (1, 0) (dims (DM.t (DM.newWith 0 1)))
  , test "Matrix.test_vertcat" $ do
      let a = DM.onesWith 2 3
          b = DM.newWith 4 3
          c = C.vcat [a, b] :: DM
      assertEqual "vertcat shape" (6, 3) (dims c)
      assertEqual "vertcat size" (DM.nnz a) (DM.nnz c)
      pureThrows (C.hcat [a, b] :: DM)
  , test "Matrix.test_horzcat" $ do
      let a = DM.onesWith 3 2
          b = DM.newWith 3 4
          c = C.hcat [a, b] :: DM
      assertEqual "horzcat shape" (3, 6) (dims c)
      assertEqual "horzcat size" (DM.nnz a) (DM.nnz c)
      pureThrows (C.vcat [a, b] :: DM)
  , -- The C# check that vertcat takes no list is a reflection test: Haskell has no vertcat at all
    test "Matrix.test_cat_list_names" $ do
      let l = [DM.onesWith 2 1, DM.onesWith 1 1]
      assertEqual "vcat" (3, 1) (dims (C.vcat l))
      assertEqual "dcat" (3, 2) (dims (C.dcat l))
      assertEqual "vvcat" (3, 1) (dims (C.vvcat l))
  , test "Matrix.test_diagcat_shadowed" $ do
      g <- newRng 1
      x <- MX.symMat"x" 2 2
      y <- MX.symSparsity "y" (Sparsity.lower 3)
      z <- MX.symMat"z" 4 2
      let l = [x, y, z]
          fMX = Function.new "fMX" l [C.dcat l :: MX]
      lsx <- mapM (\i -> SX.symSparsity "" (MX.sparsity i)) l
      let fSX = Function.new "fSX" lsx [C.dcat lsx :: SX]
          inputs = [rangeDM (Function.sparsityIn fMX i) | i <- [0 .. 2 :: Int]]
      checkFunction g fMX fSX inputs
  , test "Matrix.test_veccat" $ do
      let a = setMany [(0, 1, 2), (1, 0, 1), (1, 2, 3)] (DM.newWith 2 3)
          b = setMany [(0, 0, 4), (1, 0, 5), (2, 0, 6)] (DM.newWith 3 1)
          c = C.vvcat [a, b] :: DM
      assertEqual "veccat shape" (9, 1) (dims c)
      assertEqual "veccat size" (DM.nnz a + DM.nnz b) (DM.nnz c)
      assertEqual "numbers" [1, 2, 3, 4, 5, 6] (DM.nonzeros c)
  , test "Matrix.test_slicestepnegative" $ do
      let a1 = [1, 2, 3, 4, 5]
          a2 = col a1
          ns = minBound
          ne = maxBound
          cases = [(0, 4, -1), (4, 0, -1), (0, 4, -2), (4, 0, -2), (1, 4, -2), (4, 1, -2), (0, 3, -2), (3, 0, -2),
                   (ns, ne, -1), (ns, ne, 1), (2, ne, -1), (ns, 2, -1), (-1, ne, -1), (ns, -1, -1)]
      forM_ cases $ \(c0, c1, c2) ->
        checkArrayTol 1e-10 (show (c0, c1, c2)) (a2 !. (C.stride c0 c1 c2, 0)) (col (pySlice a1 c0 c1 c2))
  , test "Matrix.test_indexingOutOfBounds" $ do
      let y = DM.zerosWith 4 5
      pureThrows (y !. (12, 0))
      pureThrows (y !. (12, 12))
      pureThrows (y !. (0, 12))
      pureThrows (y !. (12, all_))
      pureThrows (y !. (C.range 12 15, 0))
      pureThrows (y !. (all_, 12))
      pureThrows (y !. (0, C.range 12 15))
      _ <- evaluate (y !. (-1, 2))
      pureThrows (y !. (-12, 2))
      _ <- evaluate (y !. (C.range (-3) (-1), 2))
      pureThrows (y !. (C.range (-12) (-9), 2))
      let setT i j = pureThrows (C.modify y (\m -> C.writeAt2 m i j 0))
      setT 12 0
      setT 12 12
      setT 0 12
      setT 12 all_
      setT (C.range 12 15) 0
      setT all_ 12
      setT 0 (C.range 12 15)
      _ <- evaluate (C.modify y (\m -> C.writeAt2 m (-1) 2 0))
      setT (-12) 2
      _ <- evaluate (C.modify y (\m -> C.writeAt2 m (C.range (-3) (-1)) 2 0))
      setT (C.range (-12) (-9)) 2
  , test "Matrix.test_nonmonotonous_indexing" $ do
      let a = dm [[1, 2, 3], [4, 5, 6], [7, 8, 9]]
      checkArray (a !. (list [0, 2, 1], 0)) (col [1, 7, 4])
      checkArray (a !. (0, list [0, 2, 1])) (row [1, 3, 2])
  , test "Matrix.test_IM_indexing" $ do
      let ind = [[1, 2], [4, 3]] :: [[Int]]
          b = col [1, 2, 3, 4, 5]
      checkArray (DM.get b ind) (dm [[2, 3], [5, 4]])
      checkArray (C.modify b (\m -> DM.set m (dm [[1, 2], [3, 4]]) ind)) (col [1, 1, 2, 4, 3])
      pureThrows (DM.getNz (DM.newWith 5 1) ([[1, 2], [4, 5]] :: [[Int]]))
  , test "Matrix.test_sparsity_indexing" $ do
      let b = dm [[1, 2, 3, 4, 5], [6, 7, 8, 9, 10]]
          sp = DM.sparsity (C.sparsify (dm [[1, 1, 0, 0, 0], [0, 0, 1, 0, 0]]) :: DM)
      checkArray (DM.get b sp) (dm [[1, 2, 0, 0, 0], [0, 0, 8, 0, 0]])
      checkArray (C.modify b (\m -> DM.set m (-4) sp)) (dm [[-4, -4, 3, 4, 5], [6, 7, -4, 9, 10]])
      checkArray (C.modify b (\m -> DM.set m (b * 2) sp)) (dm [[2, 4, 3, 4, 5], [6, 7, 16, 9, 10]])
      pureThrows (DM.get b (Sparsity.denseWith 4 4))
  , test "Matrix.test_index_setting" $ do
      let b0 = col [1, 2, 3, 4, 5]
          b1 = C.modify b0 (\m -> C.writeAt m 0 8)
          b2 = C.modify b1 (\m -> C.writeAt2 m 1 0 4)
          b3 = C.modify b2 (\m -> C.writeAt2 m all_ 0 7)
      checkArray b1 (col [8, 2, 3, 4, 5])
      checkArray b2 (col [8, 4, 3, 4, 5])
      checkArray b3 (col [7, 7, 7, 7, 7])
  , -- issue298 checks that reshape returns a DM: a type in Haskell
    test "Matrix.test_issue298" $ assertEqual "shape" (2, 2) (dims (C.reshape (DM.newWith 4 1) 2 2))
  , test "Matrix.test_det" $ do
      let chk a = checkArrayTol 1e-10 "det" (C.det a) (DM.new (npDet (fullDM a)))
      chk (set2 0 0 5 (DM.newWith 1 1))
      chk (setMany [(i, i, fromIntegral i + 1) | i <- [0 .. 4]] (DM.newWith 5 5))
      chk (setMany ([(i, i, fromIntegral i + 1) | i <- [0 .. 3]] ++ [(0, 4, 3), (4, 0, 7)]) (DM.newWith 5 5))
      chk (setMany [(i, j, fromIntegral (i + j)) | i <- [0 .. 4], j <- [0 .. 4]] (DM.newWith 5 5))
      forM_ [(4, 5), (5, 4)] $ \(s0, s1) ->
        chk (setMany [(i, j, fromIntegral (i + j)) | i <- [0 .. s0 - 1], j <- [0 .. s1 - 1]] (DM.newWith 5 5))
      forM_ [(4, 1), (1, 4), (4, 2), (2, 4)] $ \(e0, e1) -> do
        let (ni, nj) = if e0 == 4 then (4, 5) else (5, 4)
        chk (setMany ([(i, j, fromIntegral (i + j)) | i <- [0 .. ni - 1], j <- [0 .. nj - 1]] ++ [(e0, e1, 12)]) (DM.newWith 5 5))
      let a = setMany [(i, i, fromIntegral i + 1) | i <- [0 .. 49]] (DM.newWith 50 50)
      checkArray (C.det a / DM.new (npDet (fullDM a))) 1
  , test "Matrix.test_inv_sparsity" $ do
      simp <- GlobalOptions.getSimplificationOnTheFly
      when (not simp) $ skip "simplification on the fly disabled"
      let n = 8
          sp = Sparsity.lower n
      syms <- mapM (\i -> SX.sym ("a" ++ show i)) [0 .. Sparsity.nnz sp - 1]
      let x = SX.newWith sp (C.vcat syms :: SX)
      checkArray (DM.onesSparsity (SX.sparsity (C.inv x :: SX))) (DM.onesSparsity (SX.sparsity x))
      x2 <- SX.symSparsity "a" sp
      let x2' = C.modify x2 (\m -> C.writeAt2 m 0 (ix (n - 1)) 1)
      checkArray (DM.onesSparsity (SX.sparsity (C.inv x2' :: SX))) (DM.onesWith n n)
      x3 <- SX.symSparsity "a" sp
      let x3' = C.modify x3 (\m -> C.writeAt2 m 0 (ix (n `div` 2)) 1)
          s = C.modify (DM.onesSparsity sp) (\m -> C.writeAt2 m all_ (C.range 0 (n `div` 2 + 1)) 1)
          i = DM.onesSparsity (SX.sparsity (C.invMinor x3' :: SX))
      checkArray (C.densify i :: DM) (C.densify s)
  , test "Matrix.test_mtimes" $ do
      let a = DM.onesWith 4 3
          b = DM.onesWith 3 8
          c = DM.onesWith 8 7
      pureThrows (C.mtimesList ([] :: [DM]) :: DM)
      assertEqual "1" (4, 3) (dims (C.mtimesList [a]))
      assertEqual "2" (4, 8) (dims (C.mtimesList [a, b]))
      assertEqual "3" (4, 7) (dims (C.mtimesList [a, b, c]))
  , test "Matrix.test_remove" $ do
      let b = dm [[1, 2, 3, 4], [5, 6, 7, 8], [9, 10, 11, 12], [13, 14, 15, 16], [17, 18, 19, 20]]
      checkArray (C.modify b (\m -> DM.remove m [] [])) b
      checkArray (C.modify b (\m -> DM.remove m [] [1])) (dm [[1, 3, 4], [5, 7, 8], [9, 11, 12], [13, 15, 16], [17, 19, 20]])
      checkArray (C.modify b (\m -> DM.remove m [0, 3] [1])) (dm [[5, 7, 8], [9, 11, 12], [17, 19, 20]])
  , test "Matrix.test_comparisons" $ do
      let a = dm [[5, 4], [2, 1]]
          t = [[1, 1], [1, 1]]
          f = [[0, 0], [0, 0]]
          check c refs =
            forM_ (zip3 ["<=", "<", ">", ">=", "==", "!="] refs [0 :: Int ..]) $ \(nm, r, k) -> do
              let cd = DM.new (c :: Double)
                  lhsD = [C.le a c, C.lt a c, C.gt a c, C.ge a c, C.eq a c, C.ne a c] !! k :: DM
                  lhsM = [a C..<= cd, a C..< cd, a C..> cd, a C..>= cd, a C..== cd, a C../= cd] !! k
                  rhsD = [C.ge c a, C.gt c a, C.lt c a, C.le c a, C.eq c a, C.ne c a] !! k :: DM
                  rhsM = [cd C..>= a, cd C..> a, cd C..< a, cd C..<= a, cd C..== a, cd C../= a] !! k
              checkArrayTol 1e-10 ("A" ++ nm ++ show c) lhsD (dm r)
              checkArrayTol 1e-10 ("A" ++ nm ++ "DM") lhsM (dm r)
              checkArrayTol 1e-10 (show c ++ " reversed " ++ nm) rhsD (dm r)
              checkArrayTol 1e-10 ("DM reversed " ++ nm) rhsM (dm r)
      check (6 :: Double) [t, t, f, f, f, t]
      check 5 [t, [[0, 1], [1, 1]], f, [[1, 0], [0, 0]], [[1, 0], [0, 0]], [[0, 1], [1, 1]]]
      check 4 [[[0, 1], [1, 1]], [[0, 0], [1, 1]], [[1, 0], [0, 0]], [[1, 1], [0, 0]], [[0, 1], [0, 0]], [[1, 0], [1, 1]]]
      check 1 [[[0, 0], [0, 1]], f, [[1, 1], [1, 0]], t, [[0, 0], [0, 1]], [[1, 1], [1, 0]]]
      check 0 [f, f, t, t, f, t]
  , test "Matrix.test_truth" $ do
      assertBool "1" (DM.nonzero (col [1]))
      assertBool "0" (not (DM.nonzero (col [0])))
      assertBool "0.2" (DM.nonzero (col [0.2]))
      assertBool "-0.2" (DM.nonzero (col [-0.2]))
      pureThrows (DM.nonzero (col [2, 3]))
      pureThrows (DM.nonzero (DM.def :: DM))
  , test "Matrix.test_listslice" $ do
      let checkL d rowbase colbase =
            forM_ (permutations colbase) $ \cl -> forM_ (permutations rowbase) $ \rw -> do
              let r = setMany [(i, j, DM.toDouble (d !. (ix ri, ix cj))) | (i, ri) <- zip [0 ..] rw, (j, cj) <- zip [0 ..] cl]
                        (DM.zerosWith (length rw) (length cl))
              checkArrayTol 1e-10 (show (rw, cl)) (DM.getWith d rw cl) r
      checkL (rangeDM (Sparsity.denseWith 3 3)) [0, 1, 2] [0, 1, 2]
      checkL (rangeDM (Sparsity.denseWith 4 4)) [0, 1, 3] [0, 2, 3]
      checkL (rangeDM (Sparsity.denseWith 3 3)) [0, 0, 1] [0, 0, 1]
      checkL (rangeDM (Sparsity.denseWith 3 3)) [0, 0, 2] [0, 0, 2]
      checkL (rangeDM (Sparsity.denseWith 3 3)) [1, 1, 2] [1, 1, 2]
      let d = rangeDM (Sparsity.lower 4)
      checkL d [0, 1, 3] [0, 2, 3]
      checkL (DM.t d) [0, 1, 3] [0, 2, 3]
      checkL (rangeDM (Sparsity.rowcol [0, 1, 2] [0, 1] 4 4)) [0, 3] [0, 2]
      checkL (rangeDM (Sparsity.denseWith 2 2)) [0, 0, 0] [0, 0, 0]
      checkL (rangeDM (Sparsity.denseWith 2 2)) [0, 0, 1] [0, 0, 1]
      checkL (rangeDM (Sparsity.denseWith 2 2)) [1, 1, 0] [1, 1, 0]
      checkL (rangeDM (Sparsity.denseWith 2 2)) [1, 1, 1] [1, 1, 1]
      let d3 = rangeDM (Sparsity.lower 3)
      checkL d3 [0, 1, 2] [0, 1, 2]
      checkL (DM.t d3) [0, 1, 2] [0, 1, 2]
      checkL (rangeDM (Sparsity.rowcol [0, 2] [0, 1] 4 4)) [0, 1, 3] [0, 2, 3]
  , test "Matrix.test_diagcat" $ do
      let c = C.dcat [dm [[-1.4, -3.2], [-3.2, -28]], dm [[15, -12, 2.1], [-12, 16, -3.8], [2.1, -3.8, 15]], DM.new (1.8 :: Double), DM.new (-4 :: Double)]
          r = dm [[-1.4, -3.2, 0, 0, 0, 0, 0], [-3.2, -28, 0, 0, 0, 0, 0], [0, 0, 15, -12, 2.1, 0, 0], [0, 0, -12, 16, -3.8, 0, 0],
                  [0, 0, 2.1, -3.8, 15, 0, 0], [0, 0, 0, 0, 0, 1.8, 0], [0, 0, 0, 0, 0, 0, -4]]
      checkArray c r
  , test "Matrix.test_diag_sparse" $
      forM_ [[0, 1, 0, 0, 2, 3, 4, 5, 6, 0], [1, 2, 3, 0], [0, 1, 2, 3]] $ \n -> do
        let m = C.diag (C.sparsify (col n) :: DM) :: DM
            mm = C.sparsify (C.diag (col n) :: DM) :: DM
        assertEqual "colind" (Sparsity.colind (DM.sparsity mm)) (Sparsity.colind (DM.sparsity m))
        assertEqual "row" (Sparsity.row (DM.sparsity mm)) (Sparsity.row (DM.sparsity m))
  , test "Matrix.test_sprank" $ do
      let sr = C.sprank . (C.sparsify :: DM -> DM) . dm
      assertEqual "3" 3 (sr [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
      assertEqual "2" 2 (sr [[1, 0, 0], [0, 0, 0], [0, 0, 1]])
      assertEqual "1" 1 (sr [[0, 0, 0], [0, 0, 0], [0, 0, 1]])
      assertEqual "0" 0 (sr [[0, 0, 0], [0, 0, 0], [0, 0, 0]])
      forM_ [((1, 3), 1), ((3, 1), 1), ((2, 3), 2), ((3, 2), 2), ((3, 3), 3)] $ \((n, m), r) ->
        assertEqual (show (n, m)) r (C.sprank (DM.onesWith n m))
      assertEqual "6x4" 3 (C.sprank (setMany [(0, 0, 1), (1, 2, 1), (2, 2, 1), (5, 3, 1)] (DM.newWith 6 4)))
  , test "Matrix.test_cross" $ do
      checkArray (C.cross (col [1, 0, 0]) (col [0, 1, 0])) (col [0, 0, 1])
      checkArray (C.cross (col [1.1, 1.3, 1.7]) (col [2, 3, 13])) (col [11.8, -10.9, 0.7])
      checkArray (C.cross (row [1.1, 1.3, 1.7]) (row [2, 3, 13])) (row [11.8, -10.9, 0.7])
      let a = dm [[1.1, 1.3, 1.7], [1, 0, 0], [0, 0, 1], [4, 5, 6]]
          b = dm [[2, 3, 13], [0, 1, 0], [0, 0, 1], [1, 0, 1]]
          r = dm [[11.8, -10.9, 0.7], [0, 0, 1], [0, 0, 0], [5, 2, -5]]
      checkArray (C.cross a b) r
      checkArray (C.cross (DM.t a) (DM.t b)) (DM.t r)
      checkArray (C.crossWith a b 2) r
      checkArray (C.crossWith (DM.t a) (DM.t b) 1) (DM.t r)
  , test "Matrix.test_is_regular" $ do
      assertBool "regular" (DM.isRegular (col [1, 2]))
      assertBool "inf" (not (DM.isRegular (col [1, 1 / 0])))
      assertBool "nan" (not (DM.isRegular (DM.nanWith 2 1)))
  , test "Matrix.test_sizes" $ do
      assertEqual "diag nnz_diag" 10 (Sparsity.nnzDiag (Sparsity.diag 10))
      assertEqual "diag nnz_upper" 10 (Sparsity.nnzUpper (Sparsity.diag 10))
      assertEqual "diag nnz_lower" 10 (Sparsity.nnzLower (Sparsity.diag 10))
      assertEqual "dense nnz_lower" 55 (Sparsity.nnzLower (Sparsity.denseWith 10 10))
      assertEqual "dense nnz_upper" 55 (Sparsity.nnzUpper (Sparsity.denseWith 10 10))
      assertEqual "dense nnz_diag" 10 (Sparsity.nnzDiag (Sparsity.denseWith 10 10))
      let a = C.sparsify (dm [[1, 1, 0], [1, 0, 1], [0, 0, 0]]) :: DM
      assertEqual "nnz_diag" 1 (DM.nnzDiag a)
      assertEqual "nnz_lower" 2 (DM.nnzLower a)
      assertEqual "nnz_upper" 3 (DM.nnzUpper a)
  , test "Matrix.test_tril2symm" $ do
      checkArray (C.tril2symm (DM.t (rangeDM (Sparsity.upper 3)))) (dm [[0, 1, 3], [1, 2, 4], [3, 4, 5]])
      pureThrows (C.tril2symm (DM.onesWith 5 3) :: DM)
      pureThrows (C.tril2symm (DM.onesWith 5 5) :: DM)
  , test "Matrix.test_not_null" $ do
      x <- MX.symVec"x" 3
      _ <- evaluate (MX.newWith (Sparsity.upper 2) x)
      ok
  , test "Matrix.test_segfault" $ do
      x <- MX.symVec"x" 10
      let y = C.triu2symm (MX.newWith (Sparsity.upper 2) (x ! C.range 1 4)) :: MX
      _ <- evaluate (Function.new "f" [x] [y])
      ok
  , test "Matrix.test_append_empty" $ do
      assertEqual "1" (0, 2) (dims (C.vcat [DM.newWith 0 0, DM.newWith 0 2]))
      assertEqual "2" (5, 0) (dims (C.vcat [DM.newWith 0 0, DM.newWith 2 0, DM.newWith 3 0]))
  , test "Matrix.test_vertcat_empty" $ do
      assertEqual "1" (0, 2) (dims (C.vcat [DM.newWith 0 2, DM.newWith 0 2]))
      assertEqual "2" (4, 0) (dims (C.vcat [DM.newWith 2 0, DM.newWith 2 0]))
  , test "Matrix.test_vertsplit" $ do
      let a = DM.t (rangeDM (Sparsity.upper 5))
          v = C.vertsplitWith a [0, 2, 4, 5] :: [DM]
      assertEqual "count" 3 (length v)
      checkArray (v !! 0) (dm [[0, 0, 0, 0, 0], [1, 2, 0, 0, 0]])
      checkArray (v !! 1) (dm [[3, 4, 5, 0, 0], [6, 7, 8, 9, 0]])
      checkArray (v !! 2) (dm [[10, 11, 12, 13, 14]])
      let w = C.vertsplit a :: [DM]
      assertEqual "count" 5 (length w)
      checkArray (w !! 0) (dm [[0, 0, 0, 0, 0]])
      checkArray (w !! 4) (dm [[10, 11, 12, 13, 14]])
      let u = C.vertsplitWith a [0, 0, 3, 5] :: [DM]
      assertEqual "empty" (0, 5) (dims (u !! 0))
      checkArray (u !! 1) (dm [[0, 0, 0, 0, 0], [1, 2, 0, 0, 0], [3, 4, 5, 0, 0]])
      checkArray (u !! 2) (dm [[6, 7, 8, 9, 0], [10, 11, 12, 13, 14]])
  , test "Matrix.test_horzsplit" $ do
      let a = DM.t (rangeDM (Sparsity.upper 5))
          v = C.horzsplitWith a [0, 2, 4, 5] :: [DM]
      assertEqual "count" 3 (length v)
      checkArray (v !! 0) (dm [[0, 0], [1, 2], [3, 4], [6, 7], [10, 11]])
      checkArray (v !! 1) (dm [[0, 0], [0, 0], [5, 0], [8, 9], [12, 13]])
      checkArray (v !! 2) (col [0, 0, 0, 0, 14])
      let w = C.horzsplit a :: [DM]
      assertEqual "count" 5 (length w)
      checkArray (w !! 0) (col [0, 1, 3, 6, 10])
      checkArray (w !! 4) (col [0, 0, 0, 0, 14])
      let u = C.horzsplitWith a [0, 0, 3, 5] :: [DM]
      assertEqual "empty" (5, 0) (dims (u !! 0))
      checkArray (u !! 1) (dm [[0, 0, 0], [1, 2, 0], [3, 4, 5], [6, 7, 8], [10, 11, 12]])
      checkArray (u !! 2) (dm [[0, 0], [0, 0], [0, 0], [9, 0], [13, 14]])
  , test "Matrix.test_blocksplit" $ do
      let a = DM.t (rangeDM (Sparsity.upper 5))
          v = C.blocksplitWith a [0, 2, 4, 5] [0, 1, 3, 5] :: [[DM]]
      checkArray (v !! 0 !! 0) (col [0, 1])
      checkArray (v !! 0 !! 1) (dm [[0, 0], [2, 0]])
      checkArray (v !! 1 !! 0) (col [3, 6])
      checkArray (C.blockcat v) a
  , test "Matrix.test_solve" $ do
      let spA = Sparsity.denseWith 1 1 : concat
            [ [ Sparsity.diag n, Sparsity.denseWith n n, Sparsity.lower n, Sparsity.t (Sparsity.lower n), Sparsity.banded n 1
              , C.dcat [Sparsity.diag n, Sparsity.denseWith n n], C.dcat [Sparsity.diag n, Sparsity.lower n]
              , C.dcat [Sparsity.diag n, Sparsity.t (Sparsity.lower n)], C.dcat [Sparsity.lower n, Sparsity.t (Sparsity.lower n)]
              , Sparsity.unite (Sparsity.diag n) (Sparsity.rowcol [0] [n - 1] n n)
              , Sparsity.unite (Sparsity.diag n) (Sparsity.rowcol [0, n - 1] [n - 1, 0] n n)
              , Sparsity.unite (Sparsity.diag n) (Sparsity.triplet n n [0] [n - 1])
              , Sparsity.unite (Sparsity.diag n) (Sparsity.triplet n n [0, n - 1] [n - 1, 0]) ]
            | n <- [2 .. 4] ]
      forM_ (zip [1 ..] spA) $ \(seed, sA) -> do
        let a = DM.newWith sA (col (uniforms seed (Sparsity.nnz sA)))
            n1 = DM.size1 a
        aS <- SX.symSparsity "a" (DM.sparsity a)
        forM_ (zip [100 ..] [Sparsity.denseWith n1 1, C.vcat [Sparsity.denseWith 1 1, Sparsity.new (n1 - 1) 1], Sparsity.lower n1, Sparsity.t (Sparsity.lower n1)]) $ \(seed2, sB) -> do
          let b = DM.newWith sB (col (uniforms (seed * seed2) (Sparsity.nnz sB)))
          bS <- SX.symSparsity "B" (DM.sparsity b)
          let f = Function.new "f" [aS, bS] [C.solve aS bS :: SX]
              c = C.apply1 f [a, b]
          checkArray c (dm (npSolve (fullDM a) (fullDM b)))
  , test "Matrix.test_kron" $ do
      let a = C.sparsify (dm [[1, 0, 6], [2, 7, 0]]) :: DM
          b = C.sparsify (dm [[1, 0, 0], [2, 3, 7], [0, 0, 9], [1, 12, 13]]) :: DM
          c = C.kron a b :: DM
      assertEqual "size1" (DM.size1 a * DM.size1 b) (DM.size1 c)
      assertEqual "size2" (DM.size2 a * DM.size2 b) (DM.size2 c)
      assertEqual "nnz" (DM.nnz a * DM.nnz b) (DM.nnz c)
      checkArray c (dm (npKron (fullDM a) (fullDM b)))
  , test "Matrix.test_vec_kron" $ do
      a <- SX.symMat"A" 2 3
      b <- SX.symMat"B" 4 5
      p <- SX.symMat"P" (SX.size2 a) (SX.size1 b)
      let f = Function.new "f" [C.vec (SX.t p) :: SX, a, b] [C.vec (SX.t (C.mtimesList [a, p, b] :: SX)) :: SX]
          j = Function.factory f "f_jac" (Function.nameIn f) (("jac:" ++ head (Function.nameOut f) ++ ":" ++ head (Function.nameIn f)) : Function.nameOut f)
          jIn = [col (uniforms 7 12), dm [uniforms 8 3, uniforms 9 3], dm [uniforms (10 + k) 5 | k <- [0 .. 3]]]
      res <- head <$> C.orThrow (Function.call j jIn)
      checkArray res (C.kron (jIn !! 1) (DM.t (jIn !! 2)))
  , test "Matrix.test_repmat" $ do
      let a = dm [[1, 2], [3, 4], [5, 6]]
      checkArray (C.repmatWith a 2 3) (C.kron (DM.onesWith 2 3) a)
  , test "Matrix.test_triu" $ checkArray (C.triu (dm [[1, 2], [3, 4]])) (dm [[1, 2], [0, 4]])
  , test "Matrix.test_tril" $ checkArray (C.tril (dm [[1, 2], [3, 4]])) (dm [[1, 0], [3, 4]])
  , test "Matrix.test_nz" $ do
      let a = C.sparsify (dm [[1, 2], [0, 0], [3, 4]]) :: DM
      checkArray (DM.getNz a all_) (col [1, 3, 2, 4])
      assertEqual "nnz" 4 (DM.nnz a)
      checkArray (DM.getNz a (C.range 0 (-1))) (col [1, 3, 2])
      checkArray (DM.getNz a (0 :: Int)) (col [1])
  , -- get_nz/set_nz without ind1: Haskell's nz and writeNz
    test "Matrix.test_nz_without_ind1" $ do
      let a = C.sparsify (dm [[1, 2], [0, 0], [3, 4]]) :: DM
      checkArray (C.nz a (C.range 0 (-1))) (col [1, 3, 2])
      checkArray (C.nz a (C.list [3, 0])) (col [4, 1])
      checkArray (C.nz a 2) (col [2])
      let a' = C.modify a $ \m -> do
            C.writeNz m (C.range 0 2) (col [7, 8])
            C.writeNz m 3 9
            C.writeNz m (C.list [2]) 6
      assertEqual "nonzeros" [7, 8, 6, 9] (DM.nonzeros a')
      x <- MX.symVec"x" 4
      let f = Function.new "f" [x] [C.nz x (C.range 1 3)]
      checkArray (C.apply1 f [col [1, 2, 3, 4]]) (col [2, 3])
      y <- SX.symVec"y" 3
      assertEqual "str" "[y_0, 0, y_2]" (show (C.modify y (\m -> C.writeNz m 1 0)))
  , test "Matrix.test_norm_inf_mul" $
      forM_ [((10, 2, 8), 1), ((8, 2, 10), 2)] $ \((s0, s1, s2), seed) -> do
        let a = dm [uniforms (seed * 100 + i) s1 | i <- [1 .. s0]]
            b = dm [uniforms (seed * 1000 + i) s2 | i <- [1 .. s1]]
        checkArray (C.normInfMul a b) (C.normInf (C.mtimes a b :: DM))
        assertEqual "norm_0_mul" (DM.nnz (C.mtimes a b)) (C.norm0Mul a b)
        let zero = setMany [(i `mod` s0, (i * 3) `mod` s1, 0) | i <- [0 .. 4]]
            as = C.sparsify (zero a) :: DM
            bs = C.sparsify (setMany [(i `mod` s1, (i * 7) `mod` s2, 0) | i <- [0 .. 4]] b) :: DM
        checkArray (C.normInfMul as bs) (C.normInf (C.mtimes as bs :: DM))
        assertEqual "norm_0_mul sparse" (DM.nnz (C.mtimes as bs)) (C.norm0Mul as bs)
  , test "Matrix.test_mul3_issue_1465" $ do
      w2 <- SX.symVec"w" 2
      w3 <- SX.symVec"w" 3
      let q = DM.eye 2
          qs = SX.new q
      _ <- evaluate (C.mtimes (SX.t w2) q :: SX)
      assertThrows "Matrix product with incompatible dimensions. Lhs is 1x3 and rhs is 2x2." (return $! (C.mtimes (SX.t w3) q :: SX))
      _ <- evaluate (C.mtimesList [SX.t w2, qs, w2])
      assertThrows "Matrix product with incompatible dimensions. Lhs is 1x3 and rhs is 2x2." (return $! C.mtimesList [SX.t w3, qs, w2])
      assertThrows "Matrix product with incompatible dimensions. Lhs is 1x2 and rhs is 3x1." (return $! C.mtimesList [SX.t w2, qs, w3])
      assertThrows "Matrix product with incompatible dimensions. Lhs is 1x3 and rhs is 2x2." (return $! C.mtimesList [SX.t w3, qs, w3])
  , test "Matrix.test_chol" $
      forM_ [0 .. 3] $ \k -> do
        let a = dm [uniforms (k * 10 + i) 3 | i <- [1 .. 3]]
            h = C.mtimes a (DM.t a) :: DM
            r = C.chol h :: DM
        assertBool "triu" (DM.isTriu r)
        checkArray (C.mtimes (DM.t r) r) h
  , test "Matrix.test_skew" $ do
      let x = col [1, 7, 13]
          y = col [0.2, 0.9, 0.4]
      checkArray (C.invSkew (C.skew x :: DM)) x
      checkArray (C.mtimes (C.skew x :: DM) y) (C.cross x y)
  , test "Matrix.test_nz_overflow" $ do
      let d = col [2, 3]
      checkArray (DM.getNz d all_) d
  , -- Python DM([DM, DM]) is vcat here
    test "Matrix.test_DMcrash" $ checkArray (C.vcat [DM.new (1 :: Double), DM.new (2 :: Double)]) (col [1, 2])
  , test "Matrix.test_sparsity_operation" $ do
      let l = [DM.new (1 :: Double), DM.newWith (Sparsity.new 1 1) (1 :: Double), DM.newWith (Sparsity.new 2 1) (1 :: Double), DM.newWith (Sparsity.denseWith 2 1) (1 :: Double)]
      forM_ l $ \a -> forM_ l $ \b -> do
        let c = a * b
        if DM.nnz a == 0 || DM.nnz b == 0 then assertEqual "nnz" 0 (DM.nnz c) else assertBool "nnz > 0" (DM.nnz c > 0)
      assertEqual "sum2" 0 (DM.nnz (C.sum2 (DM.newWith (Sparsity.new 1 1) (1 :: Double)) :: DM))
  , test "Matrix.test_matlab_operations" $ do
      g <- newRng 3
      forM_ [[[1, 3], [11, 17]], [[1, 3]], [[1], [3]], [[3]]] $ \a -> do
        let nr = length a
            nc = length (head a)
            b = C.reshape (dm a) nr nc :: DM
        checkArray (C.cumsumWith b 0) (dm (npCumsum a 0))
        checkArray (C.cumsumWith b 1) (dm (npCumsum a 1))
        bs <- MX.symMat"B" nr nc
        let a0 = C.cumsumWith b 0 :: DM
            a1 = C.cumsumWith b 1 :: DM
        checkArray (C.evalf (C.cumsumWith (MX.new b) 0 :: MX)) (dm (npCumsum a 0))
        checkArray (C.evalf (C.cumsumWith b 1 :: DM)) (dm (npCumsum a 1))
        let f = Function.new "f" [bs] [MX.new a0, MX.new a1]
        checkFunction g f (Function.expand f) [b]
        let f2 = Function.deserialize (Function.serialize f)
        r0 <- C.orThrow (Function.call f [b])
        r1 <- C.orThrow (Function.call f2 [b])
        forM_ (zip r0 r1) $ \(x, y) -> checkArray x y
        let d = C.diffWith b 1 0 :: DM
        assertEqual "diff shape" (nr - 1, nc) (dims d)
        when (nr > 1) $ checkArray d (dm (zipWith (zipWith (-)) (tail a) a))
  , test "Matrix.test_singular_repmat" $
      forM_ [(nb, mb, n, m) | nb <- [0, 2], mb <- [0, 2], n <- [0, 3], m <- [0, 3]] $ \(nb, mb, n, m) -> do
        let ref = (nb * n, mb * m)
            dmr = C.repmatWith (DM.newWith nb mb) n m :: DM
            sxr = C.repmatWith (SX.newWith nb mb) n m :: SX
            mxr = C.repmatWith (MX.newWith nb mb) n m :: MX
            spr = C.repmatWith (Sparsity.new nb mb) n m :: Sparsity
        assertEqual "DM" ref (dims dmr)
        assertEqual "SX" ref (SX.size1 sxr, SX.size2 sxr)
        assertEqual "MX" ref (MX.size1 mxr, MX.size2 mxr)
        assertEqual "Sparsity" ref (Sparsity.size1 spr, Sparsity.size2 spr)
  , test "Matrix.test_serialize" $
      forM_ [DM.def, DM.new (2 :: Double), col [1, 2], dm [[1, 2], [3, 4], [5, 6]]] $ \a ->
        checkArray (DM.deserialize (DM.serialize a)) a
  , -- toarray: DM.full and DM.elements; numpy layout flags are python-only
    test "Matrix.test_toarray" $ do
      let a0 = dm [[1, 2, 0], [0, 4, 5]]
      forM_ [a0, C.sparsify a0, C.tril (dm [[1, 2], [3, 4]]), col [1, 2, 3], row [1, 2, 3], DM.new (3 :: Double), DM.newWith 3 0, DM.newWith 0 3] $ \a -> do
        let r = fullDM a
        assertEqual "rows" (DM.size1 a) (length r)
        when (not (null r)) $ assertEqual "columns" (DM.size2 a) (length (head r))
        forM_ (zip [0 ..] r) $ \(i, rw) -> forM_ (zip [0 ..] rw) $ \(j, v) ->
          assertEqual "entry" (DM.toDouble (a !. (ix i, ix j))) v
      assertEqual "elements" [1, 2, 3] (DM.elements (col [1, 2, 3]))
      assertEqual "to_double" 3 (DM.toDouble (DM.new (3 :: Double)))
  , test "Matrix.test_from_file" $ do
      tmp <- getTemporaryDirectory
      let dir = tmp ++ "/casadi_hs_from_file"
          mtx = dir ++ "/test.mtx"
          txt = dir ++ "/test.txt"
          txt2 = dir ++ "/test2.txt"
      createDirectoryIfMissing True dir
      let a0 = C.sparsify (dm [[1, 0, -6, 5, 0], [4, 0, -4e-301, 9.3e-18, 0]]) :: DM
          a = setMany [(0, 4, 0), (1, 1, 0)] a0
      DM.toFile a mtx
      assertThrows "foobar.mtx" (DM.fromFile "foobar.mtx")
      b <- DM.fromFile mtx
      assertBool "sparsity" (Sparsity.isEqual (DM.sparsity a) (DM.sparsity b))
      checkArray a b
      DM.toFile a txt
      b2 <- DM.fromFile txt
      checkArray a b2
      forM_ ["1 00 -6 5 0\n4 0 -4e-301 9.3e-18 00\n", "1 00 -6 5 0\n4 0 -4e-301 9.3e-18 00",
             "1 00 -6 5 0 \n4 0 -4e-301 9.3e-18 00   ", "1\t00\t-6\t5\t0\t\n4 0 -4e-301 9.3e-18 00\n",
             "1 00 -6 5 0\n%foobar\n4 0 -4e-301 9.3e-18 00\n"] $ \s -> do
        writeFile txt2 s
        b3 <- DM.fromFile txt2
        assertBool "sparsity" (Sparsity.isEqual (DM.sparsity a) (DM.sparsity b3))
        assertEqual "norm_1" 0 (DM.toDouble (C.norm1 (a - b3)))
      writeFile txt "1 aa 6\n4 8 9e-18\n"
      assertThrows "Parsing" (DM.fromFile txt)
      let a4 = col [3, 1 / 0, -1 / 0, 0 / 0]
      DM.toFile a4 mtx
      b4 <- DM.fromFile mtx
      checkArray a4 b4
      mapM_ removeFile [mtx, txt, txt2]
  , test "Matrix.test_norm_2" $ do
      let a = [1, 2, 3]
          r = DM.new (sqrt 14 :: Double)
      checkArray (C.evalf (C.norm2 (col a) :: DM)) r
      checkArray (C.evalf (C.norm2 (row a) :: DM)) r
      checkArray (C.evalf (C.norm2 (MX.new (col a)) :: MX)) r
      checkArray (C.evalf (C.norm2 (MX.new (row a)) :: MX)) r
      checkArray (C.evalf (C.norm2 (SX.new (col a)) :: SX)) r
      checkArray (C.evalf (C.norm2 (SX.new (row a)) :: SX)) r
  , test "Matrix.test_ldl" $ do
      DM.rng 1
      r1 <- DM.randWith 5 5
      r2 <- DM.randWith 5 5
      let h0 = C.dcat [r1, r2] :: DM
          h1 = h0 + DM.t h0 + DM.eye 10 * 2
          p0 = permutationOf 1 10
          h = DM.getWith h1 p0 p0
          (d, lt, p) = C.ldl h :: (DM, DM, [Int])
          pm = DM.getWith (DM.eye 10) all_ p
          f = C.mtimesList [C.sqrt (C.diag d :: DM), DM.eye 10 + lt, DM.t pm] :: DM
      assertBool "norm_fro" (DM.toDouble (C.normFro (h - C.mtimes (DM.t f) f) :: DM) <= 1e-14)
  , test "Matrix.test_im_bugs" $ checkArray (C.linspace (1 :: DM) (3 :: DM) 10) (C.linspace (DM.new (1.0 :: Double)) (DM.new (3.0 :: Double)) 10)
  , test "Matrix.test_linspace" $ do
      x <- MX.sym "x"
      y <- MX.sym "y"
      xs <- SX.sym "x"
      ys <- SX.sym "y"
      forM_ [(1, 3), (-2.5, 7.25), (0, 1), (1e10, 1e-10), (-1, 1)] $ \(a, b) -> forM_ [2, 3, 5, 10, 100, 1001] $ \n -> do
        let ref = npLinspace a b n
            w = " a=" ++ show a ++ " b=" ++ show b ++ " n=" ++ show n
        assertBool ("DM linspace mismatch" ++ w) (ref == DM.nonzeros (C.linspace (DM.new a) (DM.new b) n :: DM))
        let f = Function.new "f" [x, y] [C.linspace x y n :: MX]
        assertBool ("MX linspace mismatch" ++ w) (ref == DM.nonzeros (C.apply1 f [DM.new a, DM.new b]))
        let fs = Function.new "f" [xs, ys] [C.linspace xs ys n :: SX]
        assertBool ("SX linspace mismatch" ++ w) (ref == DM.nonzeros (C.apply1 fs [DM.new a, DM.new b]))
  , test "Matrix.test_linspace_mx_node_count" $ do
      x <- MX.sym "x"
      y <- MX.sym "y"
      let small = C.nNodes (C.linspace x y 5 :: MX)
          large = C.nNodes (C.linspace x y 1000 :: MX)
      assertBool ("node count grew: " ++ show (small, large)) (large < small + 5)
  , test "Matrix.test_permutation" $ do
      let n = 10
          p = permutationOf 2 n
          s = Sparsity.permutation p
      assertEqual "permutation_vector" p (Sparsity.permutationVector s)
      assertBool "is_permutation" (Sparsity.isPermutation s)
      v <- DM.randWith n 1
      checkArray (C.mtimes (DM.onesSparsity s) v) (DM.get v p)
      let s2 = Sparsity.permutationWith p True
      checkArray (DM.get (C.mtimes (DM.onesSparsity s2) v :: DM) p) v
  , test "Matrix.test_sparsity_orthonormality" $ do
      let alltests =
            [ ("is_orthonormal_rows(true)", \s -> Sparsity.isOrthonormalRowsWith s True)
            , ("is_orthonormal_columns(true)", \s -> Sparsity.isOrthonormalColumnsWith s True)
            , ("is_selection(true)", \s -> Sparsity.isSelectionWith s True)
            , ("is_orthonormal_rows(false)", \s -> Sparsity.isOrthonormalRowsWith s False)
            , ("is_orthonormal_columns(false)", \s -> Sparsity.isOrthonormalColumnsWith s False)
            , ("is_selection(false)", \s -> Sparsity.isSelectionWith s False)
            , ("is_permutation()", Sparsity.isPermutation)
            , ("is_orthonormal(false)", \s -> Sparsity.isOrthonormalWith s False)
            , ("is_orthonormal(true)", \s -> Sparsity.isOrthonormalWith s True)
            ]
          check s prop = forM_ alltests $ \(nm, t) -> assertEqual ("Call " ++ nm) (nm `elem` prop) (t s)
          sp m = DM.sparsity (C.sparsify (dm m) :: DM)
          sel = ["is_orthonormal_rows(true)", "is_orthonormal_columns(true)", "is_selection(true)", "is_orthonormal(true)"]
      forM_ [replicate 4 [0, 0, 0, 0, 0], [[0, 0, 0, 0, 0], [0, 1, 0, 0, 0], [0, 0, 0, 0, 0], [0, 0, 0, 0, 0]],
             [[0, 0, 0, 0, 0], [0, 1, 0, 0, 0], [0, 0, 0, 1, 0], [0, 0, 0, 0, 0]]] $ \m -> check (sp m) sel
      forM_ [[[0, 0, 0, 0, 0], [0, 1, 1, 0, 0], [0, 0, 0, 0, 0], [0, 0, 0, 0, 0]],
             [[0, 1, 0, 0], [1, 0, 0, 0], [0, 1, 1, 0], [0, 0, 0, 0], [0, 0, 0, 1]],
             [[0, 0, 0, 0, 0], [0, 1, 0, 0, 0], [0, 1, 0, 0, 0], [0, 0, 0, 0, 0]]] $ \m -> check (sp m) []
      check (sp [[0, 1, 0, 0, 0], [1, 0, 0, 0, 0], [0, 0, 1, 0, 0], [0, 0, 0, 1, 0]])
        ["is_orthonormal_rows(true)", "is_orthonormal_columns(true)", "is_selection(true)", "is_orthonormal_rows(false)", "is_selection(false)", "is_orthonormal(true)"]
      check (sp [[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]) (map fst alltests)
      check (sp [[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 0], [0, 0, 0, 1]])
        ["is_orthonormal_rows(true)", "is_orthonormal_columns(true)", "is_selection(true)", "is_orthonormal_columns(false)", "is_orthonormal(true)"]
  , test "Matrix.test_permutation_inv" $ do
      let n = 10
          p = Sparsity.permutation (permutationOf 3 n)
      xs <- SX.symSparsity "x" p
      xm <- MX.symSparsity "x" p
      let f0 = Function.new "f" [xs] [C.solve xs (SX.eye n) :: SX]
          f1 = Function.new "f" [xm] [C.solve xm (MX.eye n) :: MX]
      _ <- Function.generateWith f0 "f.c" Map.empty
      _ <- Function.generateWith f1 "f.c" Map.empty
      removeFile "f.c"
      r <- DM.randWith n 1
      let x0 = DM.newWith p r
      checkArray (C.apply1 f0 [x0]) (C.apply1 f1 [x0])
      let g0 = Function.new "f" [xs] [C.inv xs :: SX]
          g1 = Function.new "f" [xm] [C.inv xm :: MX]
      checkArray (C.apply1 g0 [x0]) (C.apply1 g1 [x0])
  , test "Matrix.test_mac_simplify" $ do
      let n = 10
          p = Sparsity.permutation (permutationOf 4 n)
      bs <- SX.symVec"b" n
      xs <- SX.symSparsity "x" p
      bm <- MX.symVec"b" n
      xm <- MX.symSparsity "x" p
      let f0 = Function.new "f" [xs, bs] [C.mtimes xs bs :: SX]
          f1 = Function.new "f" [xm, bm] [C.mtimes xm bm :: MX]
      r <- DM.randWith n 1
      b0 <- DM.randWith n 1
      let x0 = DM.newWith p r
      checkArray (C.apply1 f0 [x0, b0]) (C.apply1 f1 [x0, b0])
  , test "Matrix.test_logsumexp_empty" $ checkArray (C.logsumexp (DM.newWith 0 1) :: DM) (DM.new (-1/0 :: Double))
  , test "Matrix.test_linspace_nsteps" $ do
      assertThrows "must be nonnegative" (return $! (C.linspace (DM.new (0 :: Double)) (DM.new (1 :: Double)) (-1) :: DM))
      assertEqual "shape" (0, 1) (dims (C.linspace (DM.new (0 :: Double)) (DM.new (1 :: Double)) 0 :: DM))
  , test "Matrix.test_densify_value" $
      checkArray (C.densifyWith (DM.newWith (Sparsity.diag 2) (1 :: Double)) (5 :: DM)) (dm [[1, 5], [5, 1]])
  , test "Matrix.test_polyval_sparse" $ do
      checkArray (C.polyval (col [1, 2]) (DM.newWith (Sparsity.diag 2) (1 :: Double))) (dm [[3, 2], [2, 3]])
      x <- MX.sym "x"
      let f = Function.new "f" [x] [C.polyval (MX.new (dm [[1, 2]])) x :: MX]
      checkArray (C.apply1 f [3]) 5
  , test "Matrix.test_det_empty_column" $
      checkArray (C.det (DM.newWith (Sparsity.triplet 2 2 [0, 1] [0, 0]) (col [1, 2]))) 0
  , test "Matrix.test_negative_size_checks" $ do
      assertThrows "must be a multiple of n" (return $! (C.repsum (col [1, 2, 3]) 2 :: DM))
      assertThrows "Dimensions must be non-negative" (MX.symVec"x" (-1))
  , test "Matrix.test_inplace" $ do
      let n = 10
      x <- MX.symVec"x" n
      let f = Function.new "f" [x] [MX.newWith (Sparsity.diag n) x]
      assertEqual "sz_w" n (Function.szW f)
  , test "Matrix.test_split_n_zero" $ do
      let x = DM.onesWith 2 4
      assertThrows "must be a multiple of n" (return $! (C.horzsplitN x 0 :: [DM]))
      assertThrows "must be a multiple of n" (return $! (C.vertsplitN (DM.t x) 0 :: [DM]))
  , test "Matrix.test_diagsplit_offset_lengths" $
      assertThrows "offset1 and offset2 must have the same length" (return $! (C.diagsplitWith (DM.onesWith 4 4) (1 :: Int) (2 :: Int) :: [DM]))
  , test "Matrix.test_vertcat_columns" $ do
      assertThrows "Mismatching number of columns" (return $! (C.vcat [DM.onesWith 1 2, DM.onesWith 1 3] :: DM))
      assertThrows "Mismatching number of columns" (return $! (C.blockcat [[DM.new (1 :: Double), DM.new (2 :: Double)], [DM.new (3 :: Double)]] :: DM))
      assertEqual "blockcat" (2, 2) (dims (C.blockcat [[DM.new (1 :: Double), DM.new (2 :: Double)], [DM.onesWith 1 2]]))
  , test "Matrix.test_split_user_errors" $ do
      let x = DM.onesWith 2 4
      forM_ [[1, 4], [0, 3, 2, 4]] $ \o -> assertThrows "must start at 0, be nondecreasing and end at 4" (return $! (C.horzsplitWith x (o :: [Int]) :: [DM]))
      forM_ [0, -1] $ \i -> assertThrows "must be positive" (return $! (C.horzsplitWith x (i :: Int) :: [DM]))
      assertThrows "must be positive" (return $! (C.blocksplitWith (DM.onesWith 4 4) (0 :: Int) (2 :: Int) :: [[DM]]))
      assertThrows "must start at 0, be nondecreasing and end at 4" (return $! (C.diagsplitWith (DM.onesWith 4 4) [0, 1, 3 :: Int] [0, 2, 4 :: Int] :: [DM]))
      assertThrows "Reshape mismatch" (return $! (C.reshapeSparsity (DM.eye 2) (Sparsity.denseWith 4 2) :: DM))
      assertThrows "sparsity_cast" (return $! (C.sparsityCast (DM.eye 2) (Sparsity.denseWith 3 1) :: DM))
  , test "Matrix.test_repmat_negative" $ assertThrows "must be non-negative" (return $! (C.repmat (col [1, 2]) (-1) :: DM))
  , test "Matrix.test_blockcat_empty_diagsplit_offblock" $ do
      assertEqual "empty" (0, 0) (dims (C.blockcat ([] :: [[DM]])))
      assertEqual "empty row" (0, 0) (dims (C.blockcat ([[]] :: [[DM]])))
      assertEqual "one" (1, 1) (dims (C.blockcat [[], [DM.new (1 :: Double)]]))
      let x1 = dm [[1, 2], [3, 4]]
      assertThrows "outside the diagonal blocks" (return $! (C.diagsplit2 x1 (1 :: Int) :: [DM]))
      xs <- SX.symMat"x" 2 2
      assertThrows "outside the diagonal blocks" (return $! (C.diagsplit2 xs (1 :: Int) :: [SX]))
      assertThrows "outside the diagonal blocks" (return $! (C.diagsplit2 (Sparsity.denseWith 2 2) (1 :: Int) :: [Sparsity]))
      xm <- MX.symMat"x" 2 2
      assertThrows "outside the diagonal blocks is unsupported" (return $! (C.diagsplit2 xm (1 :: Int) :: [MX]))
  , test "Matrix.test_triplet_empty" $ assertEqual "shape" (0, 0) (dims (DM.triplet [] [] (DM.newWith 0 1)))
  , test "Matrix.test_triplet_default_size" $ do
      let a = DM.triplet [0, 1] [1, 0] (col [5, 6])
      assertEqual "shape" (2, 2) (dims a)
      checkArray a (dm [[0, 5], [6, 0]])
  , test "Matrix.test_eye_negative" $ do
      assertThrows "Dimensions must be non-negative" (return $! DM.eye (-1))
      assertThrows "Dimensions must be non-negative" (return $! SX.eye (-1))
      assertThrows "Dimensions must be non-negative" (return $! MX.eye (-1))
  , test "Matrix.test_horzsplit_n" $ do
      r16 <- DM.randWith 1 6
      r61 <- DM.randWith 6 1
      r15 <- DM.randWith 1 5
      r51 <- DM.randWith 5 1
      assertEqual "1" 2 (length (C.horzsplitN r16 2 :: [DM]))
      assertEqual "2" 2 (length (C.vertsplitN r61 2 :: [DM]))
      assertEqual "3" 2 (length (C.horzsplitN (DM.newWith 0 0) 2 :: [DM]))
      assertEqual "4" 2 (length (C.vertsplitN (DM.newWith 0 0) 2 :: [DM]))
      pureThrows (length (C.horzsplitN r15 2 :: [DM]))
      pureThrows (length (C.vertsplitN r51 2 :: [DM]))
  , test "Matrix.test_index_list_and_sparsity" $ do
      let a = dm [[1, 2, 3], [4, 5, 6]]
      checkArray (a ! list [0, 5]) (col [1, 6])
      checkArray (a !. (list [1], list [0, 2])) (dm [[4, 6]])
      checkArray (DM.get a (Sparsity.diagWith 2 3)) (DM.newWith (Sparsity.diagWith 2 3) (col [1, 5]))
      checkArray (C.modify a (\m -> DM.set m 0 (Sparsity.diagWith 2 3))) (dm [[0, 2, 3], [4, 0, 6]])
  , test "Matrix.test_nz_view" $ do
      let x = col [1, 2, 3, 4]
      checkArray (C.nz x 2) 3
      checkArray (C.nz x (-1)) 4
      checkArray (C.nz x (C.range 1 3)) (col [2, 3])
      checkArray (C.nz x (C.list [0, 3])) (col [1, 4])
      checkArray (C.modify x (\m -> C.writeNz m 0 7 >> C.writeNz m (C.from 2) 0)) (col [7, 2, 0, 0])
      s <- SX.symVec"s" 3
      assertEqual "str" "s_1" (show (C.nz s 1))
  , -- test_mod_and_double: Python's % operator and explicit double casts are other languages' surface
    test "Matrix.test_nonzero_structural_zero" $ do
      assertBool "DM(1, 1)" (not (DM.nonzero (DM.newWith 1 1)))
      assertBool "DM(2)" (DM.nonzero (DM.new (2 :: Double)))
  ]
