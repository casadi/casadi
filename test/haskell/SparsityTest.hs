-- | Port of test/dotnet/SparsityTest.cs (test/python/sparsity.py)
module SparsityTest (tests) where

import CasadiTest
import qualified Casadi as C
import qualified Casadi.DM as DM
import qualified Casadi.SX as SX
import qualified Casadi.MX as MX
import qualified Casadi.Function as Function
import qualified Casadi.GlobalOptions as GlobalOptions
import qualified Casadi.Sparsity as Sparsity
import Casadi (Sparsity, DM, SX, MX, (!.), all_, range)
import Control.Exception (evaluate, finally)
import Control.Monad (forM, forM_, replicateM, when)
import Data.IORef
import Data.List (sort)
import qualified Data.Map.Strict as Map
import qualified Data.Set as Set

-- | The entries of a pattern numbered 1, 2, ... in nonzero order
tomatrix :: Sparsity -> DM
tomatrix sp = C.modify (DM.onesSparsity sp) $ \d ->
  forM_ [0 .. Sparsity.nnz sp - 1] $ \k -> DM.setNz d (DM.new (fromIntegral (k + 1) :: Double)) k

ones :: Sparsity -> DM
ones = DM.onesSparsity

dense :: [[Double]] -> DM
dense = DM.new

-- | A seeded integer generator (LCG), for permutations and sizes
newtype IRng = IRng (IORef Int)

newIRng :: Int -> IO IRng
newIRng s = IRng <$> newIORef s

-- | Uniform in [0, n)
nextInt :: IRng -> Int -> IO Int
nextInt (IRng r) n = do
  s <- readIORef r
  let s' = (s * 6364136223846793005 + 1442695040888963407) `mod` (2 ^ (62 :: Int))
  writeIORef r s'
  return ((s' `div` 65536) `mod` n)

randomPermutation :: IRng -> Int -> IO [Int]
randomPermutation g n = go [0 .. n - 1] []
  where
    go [] acc = return acc
    go xs acc = do
      j <- nextInt g (length xs)
      let (a, b : c) = splitAt j xs
      go (a ++ c) (b : acc)

-- | Python helper randDM(n, m, sparsity, symm=True)
randDMSymm :: Rng -> Int -> Int -> Double -> IO DM
randDMSymm g n m density = do
  d <- if density < 1 then randDMSparse g n m density else randDM g n m
  return ((d + C.transpose d) / 2)

-- | Sizes of the diagonal blocks of a block-triangular matrix
blocks :: DM -> [Int]
blocks ar = go 0 (-1) 0 []
  where
    st = DM.sparsity ar
    row = Sparsity.row st
    colind = Sparsity.colind st
    go i acc mc out
      | i >= DM.size1 ar = reverse out
      | otherwise =
          let mc' = max (row !! (colind !! (i + 1) - 1)) mc
          in if mc' == i then go (i + 1) i mc' (i - acc : out) else go (i + 1) acc mc' out

checkBtf :: DM -> (Int, [Int], [Int], [Int], [Int], [Int], [Int]) -> IO ()
checkBtf a expected = assertEqual "btf" expected (Sparsity.btf (DM.sparsity a))

jacobianOld :: Function.Function -> Int -> Int -> Function.Function
jacobianOld f i j =
  Function.factory f (Function.name f ++ "_jac") (Function.nameIn f)
    (("jac:" ++ Function.nameOutAt f j ++ ":" ++ Function.nameInAt f i) : Function.nameOut f)

-- | A 6x4 matrix with ones at the given entries
onesAt :: [(Int, Int)] -> DM
onesAt ijs = C.modify (DM.newWith 6 4) $ \m -> forM_ ijs $ \(i, j) -> C.writeAt2 m (C.ix i) (C.ix j) 1

-- | A sparsity pattern with the given nonzeros, built by adding them
fromNz :: Int -> Int -> [(Int, Int)] -> Sparsity
fromNz n m nz = C.modify (Sparsity.new n m) $ \a -> mapM_ (\(i, j) -> Sparsity.addNz a i j) nz

-- | The nonzeros of a pattern as (row, column) pairs
nzOf :: Sparsity -> Set.Set (Int, Int)
nzOf sp = Set.fromList (zip (Sparsity.row sp) (Sparsity.getCol sp))

tests :: [Test]
tests =
  [ test "Sparsity.union" $ do
      let nza = [(0, 0), (0, 1), (2, 0), (3, 1)]
          nzb = [(0, 2), (0, 0), (2, 2)]
          a = fromNz 4 5 nza
          b = fromNz 4 5 nzb
          u = Set.union (Set.fromList nza) (Set.fromList nzb)
      assertEqual "unite" u (nzOf (Sparsity.unite a b))
  , test "Sparsity.intersection" $ do
      let nza = [(0, 0), (0, 1), (2, 0), (3, 1), (2, 3)]
          nzb = [(0, 2), (0, 0), (2, 2), (2, 3)]
          a = fromNz 4 5 nza
          b = fromNz 4 5 nzb
          i = Set.intersection (Set.fromList nza) (Set.fromList nzb)
      assertEqual "intersect" i (nzOf (Sparsity.intersect a b))
  , test "Sparsity.modify leaves the original" $ do
      let a = Sparsity.new 4 5
          b = C.modify a $ \m -> Sparsity.addNz m 1 2 >> return ()
      assertEqual "original" 0 (Sparsity.nnz a)
      assertEqual "copy" 1 (Sparsity.nnz b)
  , test "Sparsity.find_nonzero" $ do
      g <- newRng 1
      d <- randDMSparse g 20 10 0.6
      let sp = DM.sparsity d
      assertBool "is_equal" (Sparsity.isEqual sp (Sparsity.nonzeros 20 10 (Sparsity.find sp)))
  , test "Sparsity.enlarge" $ do
      let sp = C.modify (Sparsity.denseWith 3 4) $ \m -> Sparsity.enlarge m 7 8 [1, 2, 4] [0, 3, 4, 6]
      assertEqual "size" (7, 8) (Sparsity.size1 sp, Sparsity.size2 sp)
      assertEqual "nnz" 12 (Sparsity.nnz sp)
      forM_ [(r, c) | r <- [1, 2, 4], c <- [0, 3, 4, 6]] $ \(r, c) ->
        assertBool ("has " ++ show (r, c)) (Sparsity.hasNz sp r c)
  , test "Sparsity.errors" $ do
      assertThrowsKind C.RuntimeError (return $! Sparsity.unite (Sparsity.denseWith 2 2) (Sparsity.denseWith 3 3))
  , test "Sparsity.enlarge_values" $ do
      let col = [1, 2, 4]
          row = [0, 3, 4, 6]
          z = [[if i `elem` col && j `elem` row then 1 else 0 | j <- [0 .. 7]] | i <- [0 .. 6 :: Int]]
          sp = C.modify (Sparsity.denseWith 3 4) $ \m -> Sparsity.enlarge m 7 8 col row
      checkArray (ones sp) (dense z)
      -- sparse
      let sp0 = C.transpose (Sparsity.fromCcs 4 3 [0, 2, 2, 3] [1, 2, 1]) :: Sparsity
          n = fullDM (ones sp0)
          z2 = [[sum [n !! a !! b | (a, ci) <- zip [0 ..] col, ci == i, (b, rj) <- zip [0 ..] row, rj == j] | j <- [0 .. 7]] | i <- [0 .. 6 :: Int]]
          sp2 = C.modify sp0 $ \m -> Sparsity.enlarge m 7 8 col row
      checkArray (ones sp2) (dense z2)
  , test "Sparsity.NZ" $ do
      let nza = [(0, 0), (0, 1), (2, 0), (2, 3), (2, 4), (3, 1)]
          a = fromNz 4 5 nza
          b = Sparsity.triplet 4 5 (map fst nza) (map snd nza)
      checkArrayTol 1e-10 "rowcol" (tomatrix a) (tomatrix b)
  , test "Sparsity.rowcol_shadowed" $ do
      let r = [0, 1, 3]
          c = [1, 4]
          a = fromNz 4 5 [(i, j) | i <- r, j <- c]
          b = Sparsity.rowcol r c 4 5
      checkArrayTol 1e-10 "rowcol" (tomatrix a) (tomatrix b)
  , test "Sparsity.reshape" $ do
      let a = fromNz 4 5 [(0, 0), (0, 1), (2, 0), (2, 3), (2, 4), (3, 1)]
          aa = fullDM (tomatrix a)
          b = tomatrix (C.reshape a 2 10 :: Sparsity)
          b' = [[aa !! ((k + 2 * j) `mod` 4) !! ((k + 2 * j) `div` 4) | j <- [0 .. 9]] | k <- [0, 1]]
      checkArray b (dense b')
  , test "Sparsity.refcount" $ do
      let x = DM.newWith (Sparsity.lower 4) (5 :: Double)
      assertEqual "numel" 16 (Sparsity.numel (DM.sparsity (C.mtimes x x :: DM)))
  , test "Sparsity.splower" $ do
      let sp = Sparsity.fromCcs 4 3 [0, 2, 2, 3] [1, 2, 1]
      print (DM.newWith sp (1 :: Double))
      print (DM.newWith (C.tril sp :: Sparsity) (1 :: Double))
      print (Sparsity.getLower sp)
  , test "Sparsity.diag" $ do
      let a1 = fromNz 5 5 [(1, 1), (2, 4), (3, 3)]
          (s1, m1) = Sparsity.getDiag a1
      checkArray (ones s1) (dense [[0], [1], [0], [1], [0]])
      assertEqual "mapping" [0, 1] m1
      let reference = dense [[if i == j && i `elem` [1, 2, 4] then 1 else 0 | j <- [0 .. 4]] | i <- [0 .. 4 :: Int]]
          (s2, m2) = Sparsity.getDiag (fromNz 5 1 [(1, 0), (2, 0), (4, 0)])
      checkArray (ones s2) reference
      assertEqual "mapping" [0, 1, 2] m2
      let (s3, m3) = Sparsity.getDiag (fromNz 1 5 [(0, 1), (0, 2), (0, 4)])
      checkArray (ones s3) reference
      assertEqual "mapping" [0, 1, 2] m3
  , test "Sparsity.sparsityindex" $ do
      let nza = [(0, 0), (0, 1), (2, 0), (2, 3), (3, 3), (2, 4), (3, 1), (4, 1)]
          a = fromNz 5 5 nza
      b <- MX.symSparsity "b" a
      assertThrows "" (return $! MX.get b (Sparsity.diag 3))
      let d = Sparsity.diag 5
          c = MX.get b d
      assertBool "sparsity" (Sparsity.isEqual (MX.sparsity c) d)
      let f = Function.new "f" [b] [c]
          fin = DM.newWith (MX.sparsity b) (DM.new [fromIntegral k + 1 :: Double | k <- [0 .. length nza - 1] :: [Int]])
          fOut = C.apply1 f [fin]
      checkList "sparsity index" 1e-10 [1, 0, 0, 7, 0] (DM.new (DM.nonzeros fOut))
  , test "Sparsity.get_ccs" $ do
      let a = fromNz 4 5 [(0, 0), (0, 1), (2, 0), (2, 3), (3, 3), (2, 4), (3, 1)]
          (c1, r1) = Sparsity.getCcs a
          (c2, r2) = Sparsity.getCrs (Sparsity.t a)
      print (c1, r1)
      print (c2, r2)
      assertEqual "ccs of a = crs of a'" (c1, r1) (c2, r2)
  , test "Sparsity.dm_diagcat_dense" $ do
      g <- newRng 1
      ig <- newIRng 1
      forM_ [1 .. 20 :: Int] $ \_ -> do
        ai <- replicateM 10 $ do
          d <- (1 +) <$> nextInt ig 10
          randDM g d d
        let a = C.dcat ai :: DM
        perm <- randomPermutation ig (DM.size1 a)
        let ap = DM.getWith a perm perm
            (_, rp, cp, _, _, _, _) = Sparsity.btf (DM.sparsity ap)
            ar = DM.getWith ap rp cp
        assertEqual "blocks" (sort (map DM.size1 ai)) (sort (blocks ar))
  , test "Sparsity.scc_diagcat_sparse" $ do
      g <- newRng 2
      ig <- newIRng 2
      forM_ [1 .. 20 :: Int] $ \_ -> do
        ai <- replicateM 10 $ do
          d <- (1 +) <$> nextInt ig 10
          randDMSymm g d d 0.6
        let a = C.dcat ai :: DM
        perm <- randomPermutation ig (DM.size1 a)
        let ap = DM.getWith a perm perm
            (n, pv, _) = Sparsity.scc (DM.sparsity ap)
            ar = DM.getWith ap pv pv
        assertBool "n >= blocks" (n >= length ai)
        assertBool "n >= tryme" (n >= length (blocks ar))
  , test "Sparsity.dm" $ do
      let a1 = onesAt [(0, 0), (1, 2), (2, 2), (5, 3)]
      checkBtf a1 (4, [2, 3, 4, 1, 0, 5], [2, 0, 3, 1], [0, 4, 5, 6, 6], [0, 1, 2, 3, 4], [0, 3, 4, 6, 6], [0, 1, 3, 3, 4])
      let a2 = onesAt [(0, 0), (1, 2), (2, 2), (5, 3), (4, 1), (3, 0)]
      -- WART: Sparsity.spy is pure and returns (): its printing only happens when the () is forced
      evaluate (Sparsity.spy (DM.sparsity a2))
      checkBtf a2 (3, [2, 3, 0, 1, 4, 5], [0, 2, 1, 3], [0, 4, 5, 6], [0, 2, 3, 4], [0, 2, 4, 6, 6], [0, 2, 4, 4, 4])
      let a3 = a2 + DM.eye 6 !. (all_, range 0 4)
      checkBtf a3 (1, [4, 5, 0, 1, 2, 3], [0, 1, 2, 3], [0, 6], [0, 4], [0, 2, 6, 6, 6], [0, 4, 4, 4, 4])
  , test "Sparsity.jacsparsityHierarchical" $ do
      x <- SX.symVec"X" 100
      p0 <- SX.symVec"P" 1000
      p <- SX.sym "p"
      let verbose = Map.fromList [("verbose", C.toValue True)]
          g = Function.newWith "g" [C.vcat [x, p0], p] [x * p] verbose
          j = jacobianOld g 0 0
          jsp = DM.sparsity (DM.new (Function.sparsityOut j 0) !. (all_, range 0 (SX.nnz x)))
      assertBool "diag" (Sparsity.isEqual jsp (Sparsity.diag 100))
      x2 <- SX.symVec"X" 100
      p2 <- SX.symVec"P" 1000
      q <- SX.sym "p"
      let g2 = Function.newWith "g" [x2, p2, q] [C.vcat [x2 * q, p2]] verbose
          j2 = jacobianOld g2 0 0
          jsp2 = DM.sparsity (DM.new (Function.sparsityOut j2 0) !. (range 0 (SX.nnz x2), all_))
      assertBool "diag" (Sparsity.isEqual jsp2 (Sparsity.diag 100))
  , test "Sparsity.jacsparsityHierarchicalSymm" $ do
      -- WART: GlobalOptions.setHierarchicalSparsity is pure (returns ()): it must be forced to take effect
      evaluate (GlobalOptions.setHierarchicalSparsity False)
      (do
          let sp = Sparsity.banded 4129 1
          x <- MX.symVec"x" (Sparsity.size1 sp)
          let h = C.bilinWith (MX.new (DM.onesSparsity sp)) x x :: MX
              sp2 = MX.sparsity (fst (C.hessian h x) :: MX)
          assertBool "banded" (Sparsity.isEqual sp sp2))
        `finally` evaluate (GlobalOptions.setHierarchicalSparsity True)
  , test "Sparsity.rowcol" $ do
      let n = 3
          s = Sparsity.rowcol [n - 1, 0] [0, n - 1] n n
      assertEqual "colind" [0, 2, 2, 4] (Sparsity.colind s)
      assertEqual "row" [0, 2, 0, 2] (Sparsity.row s)
  , test "Sparsity.inverse" $ do
      g <- newRng 3
      d0 <- randDMSymm g 20 20 0.6
      forM_ [DM.sparsity d0, Sparsity.denseWith 4 4, Sparsity.new 4 4, Sparsity.lower 4, Sparsity.t (Sparsity.lower 4)] $ \sp -> do
        let d = ones sp
            dt = ones (DM.sparsity (C.sparsify (1 - d) :: DM))
            trial = ones (Sparsity.patternInverse sp)
        DM.printDense d
        DM.printDense dt
        DM.printDense trial
        checkArray trial dt
  , test "Sparsity.kron" $ do
      let a = C.sparsify (dense [[1, 0, 6], [2, 7, 0]]) :: DM
          b = C.sparsify (dense [[1, 0, 0], [2, 3, 7], [0, 0, 9], [1, 12, 13]]) :: DM
          c = C.kron (DM.sparsity a) (DM.sparsity b) :: Sparsity
      assertEqual "size1" (DM.size1 a * DM.size1 b) (Sparsity.size1 c)
      assertEqual "size2" (DM.size2 a * DM.size2 b) (Sparsity.size2 c)
      assertEqual "nnz" (DM.nnz a * DM.nnz b) (Sparsity.nnz c)
      checkArray (DM.newWith c (1 :: Double)) (DM.newWith (DM.sparsity (C.kron a b :: DM)) (1 :: Double))
  , test "Sparsity.nz_method" $ do
      g <- newRng 4
      ig <- newIRng 4
      let n = 20
          m = 25
      d <- randDMSparse g n m 0.5
      let dd = C.densify (C.vec d :: DM) :: DM
          dn = DM.nonzeros d
          sp = DM.sparsity d
      zs <- Set.toList . Set.fromList <$> replicateM 200 (nextInt ig (n * m))
      let zres = Sparsity.getNz sp zs
          hits = [(r, z) | (r, z) <- zip zres zs, r >= 0]
          misses = [z | (r, z) <- zip zres zs, r < 0]
          ddv = concat (fullDM dd)
      assertEqual "hits" (map ((dn !!) . fst) hits) (map ((ddv !!) . snd) hits)
      forM_ misses $ \z -> assertEqual "miss" 0 (ddv !! z)
  , test "Sparsity.serialize" $
      forM_ [Sparsity.def, Sparsity.denseWith 4 5, Sparsity.lower 5] $ \a -> do
        let b = Sparsity.deserialize (Sparsity.serialize a)
        if Sparsity.isNull a
          then assertBool "null" (Sparsity.isNull b)
          else checkArray (DM.newWith a (1 :: Double)) (DM.newWith b (1 :: Double))
  , test "Sparsity.is_subset" $
      forM_ [ (Sparsity.lower 3, Sparsity.denseWith 3 3), (Sparsity.diag 3, Sparsity.denseWith 3 3)
            , (Sparsity.diag 3, Sparsity.lower 3), (Sparsity.new 3 3, Sparsity.lower 3) ] $ \(p0, p1) -> do
        assertBool "subset" (Sparsity.isSubset p0 p1)
        assertBool "not subset" (not (Sparsity.isSubset p1 p0))
  , test "Sparsity.is_compactible" $ do
      assertEqual "full" (True, [0, 2], [1, 3]) (Sparsity.isCompactible (fromNz 4 5 [(0, 1), (2, 1), (0, 3), (2, 3)]))
      let (okp, _, _) = Sparsity.isCompactible (fromNz 4 5 [(0, 1), (2, 1), (2, 3)])
      assertBool "partial" (not okp)
      assertEqual "rowcol" (True, [0, 2], [1, 3]) (Sparsity.isCompactible (Sparsity.rowcol [0, 2] [1, 3] 4 5))
      assertEqual "empty" (True, [], []) (Sparsity.isCompactible (Sparsity.new 3 4))
      assertEqual "dense" (True, [0, 1, 2], [0, 1, 2, 3]) (Sparsity.isCompactible (Sparsity.denseWith 3 4))
      let (okd, _, _) = Sparsity.isCompactible (Sparsity.diag 4)
      assertBool "diag" (not okd)
  , test "Sparsity.star_coloring_cutoff" $ do
      let sp = Sparsity.denseWith 4 4
      forM_ [0, 1] $ \ordering -> do
        assertBool "cutoff 2" (Sparsity.isNull (Sparsity.starColoringWith sp ordering 2))
        assertBool "cutoff 2 (2)" (Sparsity.isNull (Sparsity.starColoring2With sp ordering 2))
        assertEqual "cutoff 4" 4 (Sparsity.size2 (Sparsity.starColoringWith sp ordering 4))
      forM_ [False, True] $ \newAlgo -> do
        let (r, _) = Sparsity.starColoringNewWith sp (Map.fromList [("cutoff", C.VInt 2), ("new_algo", C.VBool newAlgo)])
        assertBool "new cutoff" (Sparsity.isNull r)
  , test "Sparsity.compressed_dense_short_form" $
      forM_ [Sparsity.denseWith 2 3, Sparsity.denseWith 2 0, Sparsity.denseWith 1 1] $ \sp -> do
        let v = Sparsity.compressWith sp False
        assertEqual "length" 3 (length v)
        assertBool "round trip" (Sparsity.isEqual (Sparsity.compressed v) sp)
  , test "Sparsity.repr_el_range" $ do
      let sp = Sparsity.triplet 3 4 [0, 2, 1, 0] [0, 0, 2, 3]
      assertEqual "repr" "nonzero index 3 (row 0, col 3)" (Sparsity.reprEl sp 3)
      forM_ [-1, 4, 5] $ \k -> assertThrows "out of range for 4 nonzeros" (return $! length (Sparsity.reprEl sp k))
  , test "Sparsity.get_nz_range" $ do
      forM_ [Sparsity.denseWith 2 2, Sparsity.triplet 3 4 [0, 2, 1, 0] [0, 0, 2, 3]] $ \sp ->
        assertThrows "out of bounds" (return $! length (Sparsity.getNz sp [0, 99]))
      assertEqual "negative" [3, -1] (Sparsity.getNz (Sparsity.denseWith 2 2) [3, -1])
  , test "Sparsity.star_coloring_symmetric" $
      forM_ [Sparsity.upper 3, Sparsity.denseWith 2 3] $ \sp -> do
        assertThrows "requires a symmetric pattern" (return $! Sparsity.starColoring sp)
        assertThrows "requires a symmetric pattern" (return $! Sparsity.starColoring2 sp)
  , test "Sparsity.banded_wide" $ do
      assertBool "5" (Sparsity.isEqual (Sparsity.banded 4 5) (Sparsity.denseWith 4 4))
      assertBool "3" (Sparsity.isEqual (Sparsity.banded 4 3) (Sparsity.denseWith 4 4))
      assertEqual "empty" (0, 0) (Sparsity.size (Sparsity.banded 0 2))
      assertThrows "should be smaller than size" (return $! Sparsity.band 4 4)
  , test "Sparsity.density_empty" $
      forM_ [Sparsity.new 0 3, Sparsity.new 0 0, Sparsity.denseWith 3 0] $ \sp ->
        assertEqual "density" 100 (Sparsity.density sp)
  , test "Sparsity.triplet_bounds_message" $
      assertThrows "Row index (2) out of bounds [0,2[" (return $! Sparsity.triplet 2 2 [2] [0])
  , test "Sparsity.scc_square" $
      assertThrows "Expected a square pattern" (return $! Sparsity.scc (Sparsity.denseWith 2 3))
  , test "Sparsity.eq_foreign_operand" $
      -- Python data-model parts (== against int/str, TypeError on sp + 3) have no Haskell counterpart
      assertBool "is_equal" (Sparsity.isEqual (Sparsity.diag 3) (Sparsity.diag 3))
  -- test_operators: C#/Python operators on Sparsity; Haskell uses unite/intersect/isEqual (see union/intersection)
  , test "Sparsity.concat_params" $ do
      let a = Sparsity.diag 2
      assertEqual "hcat" (2, 4) (Sparsity.size (C.hcat [a, a] :: Sparsity))
      assertEqual "hcat nnz" 4 (Sparsity.nnz (C.hcat [a, a] :: Sparsity))
      assertBool "dcat" (Sparsity.isEqual (C.dcat [a, a] :: Sparsity) (Sparsity.diag 4))
      assertEqual "vvcat" 4 (Sparsity.nnz (C.vvcat [a, a] :: Sparsity))
      assertEqual "vcat" (6, 2) (Sparsity.size (C.vcat [a, a, a] :: Sparsity))
  ]
