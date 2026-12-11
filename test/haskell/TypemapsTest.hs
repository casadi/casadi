{-# LANGUAGE RankNTypes #-}
-- | Port of test/dotnet/TypemapsTest.cs (test/python/typemaps.py).
-- Python/C# dynamic operand mixing becomes static types here: a mixed DM/SX/MX operation
-- converts explicitly (fromDM, SX.new, MX.new), and the result type is checked by the compiler.
module TypemapsTest (tests) where

import CasadiTest
import qualified Casadi as C
import qualified Casadi.DM as DM
import qualified Casadi.SX as SX
import qualified Casadi.MX as MX
import qualified Casadi.Function as Function
import qualified Casadi.Options as Options
import qualified Casadi.Sparsity as Sparsity
import qualified Casadi.StringSerializer as StringSerializer
import Casadi (DM, SX, MX, Value (..), (!.), (.>), (*^), (^*), all_)
import Casadi.Matrix (Matrix)
import qualified Casadi.Matrix as M
import Control.Exception (evaluate)
import Control.Monad (forM_)
import qualified Data.Map.Strict as Map

dense :: [[Double]] -> DM
dense = DM.new

-- | f evaluated numerically
callF :: Function.Function -> [DM] -> IO [DM]
callF f xs = C.orThrow (Function.call f xs)

-- | Python doit(z, s, fun) of test_autoconversionMX: r = fun z s on the symbols z, s; the function
-- [z, s] -> [r] evaluated equals dmfun on the evaluated symbols.
-- WART: written without Matrix m: generic code cannot call Function.new (its LitDefault resolves
-- through the incoherent instance, not the Matrix superclass forall n. LitDefault n m), nor apply a
-- polymorphic (forall a. Matrix a => ...) operation; so the call sites instantiate both.
doit :: String -> Function.Function -> Function.Function -> (DM -> DM -> DM) -> IO ()
doit what f fid dmfun = do
  let fill :: Sparsity.Sparsity -> [Double] -> DM
      fill sp vs = DM.newWith sp (DM.new (take (Sparsity.nnz sp) vs))
      fin = [fill (Function.sparsityIn f (0 :: Int)) [1.3, 2.7, 9.4, 1.0], fill (Function.sparsityIn f (1 :: Int)) [0.3, 2.4, 1.4, 1.7]]
  [fout] <- callF f fin
  [zv, sv] <- callF fid fin
  checkArrayTol 1e-10 what (dmfun zv sv) fout

doitSX :: String -> SX -> SX -> Op -> IO ()
doitSX k z s (Op fun) = doit k (Function.new "f" [z, s] [fun z s]) (Function.new "f" [z, s] [z, s]) fun

doitMX :: String -> MX -> MX -> Op -> IO ()
doitMX k z s (Op fun) = doit k (Function.new "f" [z, s] [fun z s]) (Function.new "f" [z, s] [z, s]) fun

-- | A binary operation for every matrix type
newtype Op = Op (forall a. Matrix a => a -> a -> a)

arith :: [(String, Op)]
arith =
  [ ("-z", Op (\z _ -> negate z))
  , ("z+s", Op (\z s -> z + s))
  , ("s+z", Op (\z s -> s + z))
  , ("s*z", Op (\z s -> s * z))
  , ("z*s", Op (\z s -> z * s))
  , ("z-s", Op (\z s -> z - s))
  , ("s-z", Op (\z s -> s - z))
  , ("z/s", Op (\z s -> z / s))
  , ("s/z", Op (\z s -> s / z))
  , ("z**s", Op (\z s -> z ** s))
  , ("s**z", Op (\z s -> s ** z))
  , ("fmin(s,z)", Op (\z s -> C.fmin s z))
  , ("fmax(s,z)", Op (\z s -> C.fmax s z))
  , ("constpow(s,z)", Op (\z s -> C.constpow s z))
  , ("constpow(z,s)", Op (\z s -> C.constpow z s))
  , ("atan2(s,z)", Op (\z s -> C.atan2 s z))
  , ("atan2(z,s)", Op (\z s -> C.atan2 z s))
  , ("copysign(z,s)", Op (\z s -> C.copysign z s))
  , ("copysign(s,z)", Op (\z s -> C.copysign s z))
  , ("z@s", Op (\z s -> C.mtimes z s))
  , ("s@z", Op (\z s -> C.mtimes s z))
  , ("floor(z/s)", Op (\z s -> C.floor (z / s)))
  , ("floor(z)", Op (\z _ -> C.floor z))
  , ("ceil(z)", Op (\z _ -> C.ceil z))
  ]

-- z@s and s@z need conforming shapes: scalars, or both 2x2
conforms :: (Int, Int) -> (Int, Int) -> Bool
conforms (z1, z2) (s1, s2) = z2 == s1 && s2 == z1

skipMat :: String -> (Int, Int) -> (Int, Int) -> Bool
skipMat k zs ss = k `elem` ["z@s", "s@z"] && not (conforms zs ss)

tests :: [Test]
tests =
  -- test_memleak, test_memleak_use_after_close: no manual disposal in Haskell (garbage collected)
  [ test "Typemaps.sanity" $ do
      let a = DM.new [1, 2, 3 :: Double]
      assertBool "DM" (DM.nonzero (C.abs (C.normInf a) .> (1 :: DM)))
      let s = SX.new (1 :: Double)
      assertBool "SX" (SX.nonzero (s .> 0))
      assertBool "SX abs" (SX.nonzero (C.abs s .> 0))
      -- WART: MX has no nonzero (truth value) without evaluation; checked through evalf
      let m = MX.new (1 :: Double)
      assertBool "MX" (DM.nonzero (C.evalf (m .> 0)))
  , test "Typemaps.0" $
      forM_ [[[1, 2, 3], [4, 5, 6]], [[1, 2], [3, 4], [5, 6]], [[3.2, 4.6, 9.9]], [[7]], [[1], [2]]] $ \m -> do
        let zt = C.transpose (C.transpose (dense m)) :: DM
        checkArray zt (dense m)
        assertEqual "full" m (DM.full zt)
  , test "Typemaps.1" $ do
      let m = DM.newWith (Sparsity.fromCcs 4 3 [0, 2, 2, 3] [1, 2, 1]) (DM.new [3, 2.3, 8 :: Double])
          zt = C.transpose (C.transpose m) :: DM
      checkArray m zt
      checkArray (dense (DM.full zt)) m
  , test "Typemaps.conversion" $ do
      let w = DM.newWith (Sparsity.fromCcs 4 3 [0, 2, 2, 3] [1, 2, 1]) (DM.new [3, 2.3, 8 :: Double])
      assertEqual "nonzeros" [3, 2.3, 8] (DM.nonzeros w)
      assertEqual "full" [[0, 0, 0], [3, 0, 8], [2.3, 0, 0], [0, 0, 0]] (DM.full w)
      assertEqual "elements" [0, 3, 2.3, 0, 0, 0, 0, 0, 0, 8, 0, 0] (DM.elements w)
      assertEqual "to_double" 2.5 (DM.toDouble (DM.new (2.5 :: Double)))
      assertEqual "to_int" 7 (DM.toInt (DM.new (7 :: Double)))
  , test "Typemaps.conversion_dict" $ do
      x <- SX.sym "x"
      let fx = Function.new "fx" [x] [x]
          inp = Map.fromList
            [ ("bool", VBool True), ("int", VInt 3), ("long", VInt 3000000000), ("double", VDouble 2.5)
            , ("string", VString "säλ"), ("doubles", C.toValue [1.5, 2.5 :: Double]), ("longs", C.toValue [1, 2 :: Int])
            , ("bools", C.toValue [True, False]), ("strings", C.toValue ["a", "b"])
            , ("doubles2", C.toValue [[1, 2], [3 :: Double]]), ("longs2", C.toValue [[1, 2], [3 :: Int]])
            , ("dict", VDict (Map.fromList [("k", VInt 1), ("n", VDict (Map.fromList [("j", VString "v")]))]))
            , ("function", C.toValue fx), ("functions", VList [C.toValue fx, C.toValue fx])
            , ("mixed", VList [VString "a", VInt 1]) ]
          o = Options.sanitize inp
          get k = Map.findWithDefault VNone k o
          showV = show . get
      assertEqual "bool" "VBool True" (showV "bool")
      assertEqual "int" "VInt 3" (showV "int")
      assertEqual "long" "VInt 3000000000" (showV "long")
      assertEqual "double" "VDouble 2.5" (showV "double")
      assertEqual "string" (show (VString "säλ")) (showV "string")
      assertEqual "doubles" "VList [VDouble 1.5,VDouble 2.5]" (showV "doubles")
      assertEqual "longs" "VList [VInt 1,VInt 2]" (showV "longs")
      assertEqual "bools" "VList [VBool True,VBool False]" (showV "bools")
      assertEqual "strings" "VList [VString \"a\",VString \"b\"]" (showV "strings")
      -- WART: a length-1 C++ vector comes back as a scalar in a Value (the runtime ignores swig_rv_is_seq)
      assertEqual "doubles2" "VList [VList [VDouble 1.0,VDouble 2.0],VList [VDouble 3.0]]" (showV "doubles2")
      assertEqual "longs2" "VList [VList [VInt 1,VInt 2],VList [VInt 3]]" (showV "longs2")
      assertEqual "dict" "VDict (fromList [(\"k\",VInt 1),(\"n\",VDict (fromList [(\"j\",VString \"v\")]))])" (showV "dict")
      case get "function" of
        VObject _ -> ok
        v -> assertBool ("function: " ++ show v) False
      case get "functions" of
        VList [VObject _, VObject _] -> ok
        v -> assertBool ("functions: " ++ show v) False
      assertEqual "mixed" "VList [VString \"a\",VInt 1]" (showV "mixed")
      -- options with typed values reach casadi
      y <- SX.sym "y"
      let f = Function.newWith "f" [x, y] [x + y] (Map.fromList [("default_in", C.toValue [3, 4 :: Double]), ("is_diff_in", C.toValue [True, False])])
      assertEqual "default_in" 4 (Function.defaultIn f 1)
      assertEqual "is_diff_in" [True, False] (Function.isDiffIn f)
      let f2 = Function.newWith "f" [x, y] [x + y] (Map.fromList [("default_in", C.toValue [3, 4 :: Int])])
      assertEqual "default_in ints" 4 (Function.defaultIn f2 1)
      assertThrows "OT_STRING cannot be cast to OT_BOOL"
        (return $! Function.nIn (Function.newWith "f" [x] [x] (Map.fromList [("verbose", VString "true")])))
  -- WART: VList [] has no element type; casadi wants a double vector for default_in (C# double[0] keeps it)
  , test "Typemaps.conversion_dict_empty_arrays" $ do
      let sanitized v = Map.findWithDefault VNone "o" (Options.sanitize (Map.fromList [("o", v)]))
      assertEqual "[]" "VList []" (show (sanitized (VList [])))
      assertEqual "[[]]" "VList []" (show (sanitized (C.toValue ([] :: [[Double]]))))
      _ <- evaluate (Function.nIn (Function.newWith "f" ([] :: [SX]) [SX.new (1 :: Double)] (Map.fromList [("default_in", VList [])])))
      ok
  , test "Typemaps.autoconversion" $ do
      let x = 2.3
          s = dense [[1, 2], [3, 4]]
          n = DM.full s
          elementwise op = dense [[op x v | v <- r] | r <- n]
      checkArray (x *^ s) (s ^* x)
      checkArray (x *^ s) (elementwise (*))
      checkArray (C.fromDouble x / s) (1 / (s / C.fromDouble x))
      checkArray (C.fromDouble x / s) (elementwise (/))
      checkArray (C.fromDouble x - s) (negate (s - C.fromDouble x))
      checkArray (C.fromDouble x - s) (elementwise (-))
      checkArray (C.fromDouble x + s) (s + C.fromDouble x)
      checkArray (C.fromDouble x + s) (elementwise (+))
      -- Python in-place w += s on a float: no in-place operators in Haskell
  , test "Typemaps.matmul" $ do
      let a = dense [[1, 3], [4, 5]]
          b = dense [[7, 2], [0, 9]]
          ab = C.mtimes a b :: DM
      checkArray ab (dense [[7, 29], [28, 53]])
      as_ <- SX.symMat"x" 2 2
      bs <- SX.symMat"x" 2 2
      forM_ [C.mtimes as_ bs, C.mtimes as_ b, C.mtimes a bs, SX.new (C.mtimes a b :: DM)] $ \y -> do
        [r] <- callF (Function.new "y" [as_, bs] [y :: SX]) [a, b]
        checkArray r ab
      am <- MX.symMat"x" 2 2
      bm <- MX.symMat"x" 2 2
      forM_ [C.mtimes am bm, C.mtimes am b, C.mtimes a bm, MX.new (C.mtimes a b :: DM)] $ \y -> do
        [r] <- callF (Function.new "y" [am, bm] [y :: MX]) [a, b]
        checkArray r ab
  , test "Typemaps.autoconversionMX" $ do
      let szSX z = (SX.size1 z, SX.size2 z)
          szMX z = (MX.size1 z, MX.size2 z)
      -- symbols against symbols
      xs <- mapM (\(n, m) -> SX.symMat"x" n m) [(1, 1), (1, 1), (2, 2)]
      ss <- mapM (\(n, m) -> SX.symMat"x" n m) [(1, 1), (1, 1), (2, 2)]
      forM_ xs $ \z -> forM_ ss $ \s -> forM_ arith $ \(k, op) ->
        if skipMat k (szSX z) (szSX s) then ok else doitSX k z s op
      ms <- mapM (\(n, m) -> MX.symMat"x" n m) [(1, 1), (2, 2)]
      ms2 <- mapM (\(n, m) -> MX.symMat"x" n m) [(1, 1), (2, 2)]
      forM_ ms $ \z -> forM_ ms2 $ \s -> forM_ arith $ \(k, op) ->
        if skipMat k (szMX z) (szMX s) then ok else doitMX k z s op
      -- symbols against constants: Python's nums (DM 2x2, DM(4), 4.0), converted explicitly
      let nums = [dense [[1, 2], [3, 4]], DM.new (4 :: Double), DM.new (4.0 :: Double)]
      forM_ nums $ \d -> do
        forM_ xs $ \z -> forM_ arith $ \(k, Op fun) ->
          if skipMat k (szSX z) (DM.size1 d, DM.size2 d) then ok else do
            let f = Function.new "f" [z] [fun z (SX.new d)]
                fin = [DM.newWith (Function.sparsityIn f (0 :: Int)) (DM.new (take (SX.nnz z) [1.3, 2.7, 9.4, 1.0 :: Double]))]
            [fout] <- callF f fin
            checkArrayTol 1e-10 k (fun (head fin) d) fout
        forM_ ms $ \z -> do
          let s = MX.new d
          [r1] <- callF (Function.new "f" [z] [z + s]) [DM.onesSparsity (MX.sparsity z)]
          checkArray r1 (DM.onesSparsity (MX.sparsity z) + d)
  , test "Typemaps.operator_array_priority_deferral" $ do
      -- __array_priority__ is Python-only; the static result types are checked by the compiler
      let d = dense [[1, 2]]
      m <- MX.symMat"m" 1 2
      let _ = C.plus d m :: MX
          _ = C.plus m d :: MX
          _ = C.plus d (dense [[3, 4]]) :: DM
          _ = C.plus d (2 :: Double) :: DM
          _ = C.times (2 :: Double) d :: DM
      ok
  , test "Typemaps.conversion_operators" $ do
      -- the result types of comparisons are static: SX for SX, MX for MX
      x <- SX.symMat"x" 2 2
      y <- MX.symMat"y" 2 2
      let sxs = [x .> x, C.ge x x, C.le x x, C.lt x x, C.eq x x, C.ne x x] :: [SX]
          mxs = [y .> y, C.ge y y, C.le y y, C.lt y y, C.eq y y, C.ne y y] :: [MX]
      assertEqual "sx" 6 (length (map SX.size1 sxs))
      assertEqual "mx" 6 (length (map MX.size1 mxs))
  , test "Typemaps.set" $ do
      let goal = dense [[1], [2], [3]]
      forM_ [DM.new [1, 2, 3 :: Double], dense [[1, 2, 3]]] $ \value -> do
        let w = C.modify goal $ \m -> C.writeNz m all_ value
        checkArray w goal
      checkArray (C.modify goal $ \m -> C.writeAt2 m all_ all_ goal) goal
  , test "Typemaps.DMSXcast" $ do
      let w = SX.new (dense [[1, 2, 3], [4, 5, 6]])
      assertEqual "size" (2, 3) (SX.size1 w, SX.size2 w)
  , test "Typemaps.DMMXcast" $ do
      let w = MX.new (dense [[1, 2, 3], [4, 5, 6]])
      assertEqual "size" (2, 3) (MX.size1 w, MX.size2 w)
  , test "Typemaps.DMSX" $ do
      x <- SX.sym "x"
      let f = Function.new "f" [x] [SX.new (dense [[1, 2, 3], [4, 5, 6]])]
          [w] = C.apply f (Function.sxIn f)
      assertEqual "size" (2, 3) (SX.size1 w, SX.size2 w)
  , test "Typemaps.DMMX" $ do
      x <- MX.sym "x"
      let f = Function.new "f" [x] [MX.new (dense [[1, 2, 3], [4, 5, 6]])]
          [w] = C.apply f (Function.mxIn f)
      assertEqual "size" (2, 3) (MX.size1 w, MX.size2 w)
  , test "Typemaps.setgetslice" $ do
      let w = C.modify (dense [[0, 0]]) $ \m -> C.writeAt2 m all_ all_ (dense [[1, 2]])
      checkArray w (dense [[1, 2]])
      assertEqual "get" [[1, 2]] (DM.full w)
      let w2 = C.modify (dense [[0], [0]]) $ \m -> C.writeAt2 m all_ all_ (DM.new [1, 3 :: Double])
      checkArray w2 (dense [[1], [3]])
  , test "Typemaps.vertcatprecedence" $ do
      let a = DM.new [1, 2 :: Double]
      assertEqual "DM" 4 (DM.size1 (C.vcat [a, a] :: DM))
      assertEqual "DM list" 5 (DM.size1 (C.vcat [a, DM.new [1, 2, 3 :: Double]] :: DM))
      let b = MX.new a
      -- Python vcat(MX, [1,2,3]): the list converts to MX; here explicitly
      print (C.vcat [b, MX.new (DM.new [1, 2, 3 :: Double])] :: MX)
      assertEqual "MX" 5 (MX.size1 (C.vcat [b, C.fromDM (DM.new [1, 2, 3 :: Double])] :: MX))
  , test "Typemaps.issue190" $ do
      x <- SX.sym "x"
      m <- MX.sym "x"
      _ <- evaluate (x * 1)
      _ <- evaluate (x * 1.2)
      _ <- evaluate (m * 1.0)
      ok
  , test "Typemaps.array_cat" $ do
      x <- SX.symMat"x" 4 3
      let r = C.hcat [x, SX.new (DM.onesWith 4 3)] :: SX
      assertEqual "size" (4, 6) (SX.size1 r, SX.size2 r)
  , test "Typemaps.issue" $ do
      let sp = Sparsity.fromCcs 4 3 [0, 2, 2, 3] [1, 2, 1]
          b = [0.738, 0.39, 0.99]
      _ <- evaluate (DM.newWith sp (DM.new b))
      _ <- evaluate (DM.newWith sp (dense [b]))
      ok
  , test "Typemaps.issue314" $ do
      _ <- evaluate (SX.newWith (Sparsity.diag 3) (SX.new (DM.new [1, 2, 3 :: Double])))
      ok
  , test "Typemaps.setAll_365" $ do
      forM_ [DM.new (4 :: Double), DM.new [4 :: Double], dense [[4]]] $ \i ->
        checkArray (C.modify (DM.onesWith 5 5) $ \m -> C.writeAt2 m all_ all_ i) (DM.onesWith 5 5 * 4)
      checkArray (C.modify (DM.onesWith 5 5) $ \m -> C.writeAt2 m all_ all_ 4) (DM.onesWith 5 5 * 4)
  , test "Typemaps.casting_DM" $ do
      x <- SX.sym "x"
      let f = Function.new "f" [x] [x]
      [r] <- callF f [DM.new (4 :: Double)]
      assertEqual "DM" 4 (DM.toDouble r)
      [r2] <- callF f [4]
      assertEqual "literal" 4 (DM.toDouble r2)
      y <- SX.sym "y"
      _ <- evaluate (C.apply1 f [y] :: SX)
      ym <- MX.sym "y"
      _ <- evaluate (C.apply1 f [ym] :: MX)
      named <- C.orThrow (Function.call f (Map.fromList [("i0", DM.new (4 :: Double))]))
      assertEqual "dict" 4 (DM.toDouble (named Map.! "o0"))
  , test "Typemaps.bytes_typemaps" $ do
      y <- SX.sym "y"
      assertEqual "SX name" "y" (SX.name y)
      let u = "äλ€😀"
      su <- SX.sym u
      assertEqual "unicode SX name" u (SX.name su)
      mu <- MX.sym u
      assertEqual "unicode MX name" u (MX.name mu)
      assertEqual "unicode str" u (show su)
      assertEqual "sanitize value" (show (VString u)) (show (Options.sanitize (Map.fromList [("o", VString u)]) Map.! "o"))
      assertBool "sanitize key" (Map.member u (Options.sanitize (Map.fromList [(u, VInt 1)])))
      z <- SX.sym "a\0b"
      assertEqual "embedded NUL" "a\0b" (SX.name z)
  , test "Typemaps.bytes_typemaps_exception_message" $ do
      x <- SX.sym "x"
      let u = "äλ€😀"
      assertThrows ("Got '" ++ u ++ "'") (return $! Function.nIn (Function.new u [x] [x]))
  , test "Typemaps.OUTPUT" $ do
      a <- SX.symMat"A" 3 3
      let (q, r) = C.qr a :: (SX, SX)
      assertEqual "sizes" ((3, 3), (3, 3)) ((SX.size1 q, SX.size2 q), (SX.size1 r, SX.size2 r))
  , test "Typemaps.ufuncsum" $
      assertEqual "sum" 6 (sum (DM.nonzeros (DM.new [1, 2, 3 :: Double])))
  , test "Typemaps.sxmatrix" $ do
      -- WART: without the signature, the LitDefault of Function.new types val's argument as Double
      let val :: SX -> DM
          val e = head (C.apply (Function.new "f" ([] :: [SX]) [e]) ([] :: [DM]))
          a = dense [[1, 2], [3, 4]]
          at = dense [[1, 3], [2, 4]]
      forM_ [1 .. 3 :: Int] $ \_ -> do
        checkArray (val (SX.new a)) a
        checkArray (val (C.transpose (SX.new at))) a
  , test "Typemaps.issue1158" $ do
      assertEqual "0x2" (0, 2) (DM.size1 (DM.newWith 0 2), DM.size2 (DM.newWith 0 2))
      -- WART: DM.new [[]] or DM.new ([] :: [Double]) give 0x0 / 0x1 as in C#, (2,0) needs DM.newWith 2 0
      assertEqual "[]" (0, 1) (DM.size1 (DM.new ([] :: [Double])), DM.size2 (DM.new ([] :: [Double])))
  , test "Typemaps.matrices" $ do
      let d = DM.onesWith 2 2
          fin = C.modify (DM.newWith (DM.sparsity d) (0 :: Double)) $ \m -> C.writeAt2 m all_ all_ (dense [[1, 2], [3, 4]])
      checkArray fin (dense [[1, 2], [3, 4]])
  -- test_None: null references do not exist in Haskell
  , test "Typemaps.GenericTypeBoolean" $ do
      requireNlpsol "ipopt"
      x <- SX.sym "x"
      -- an SX option value does not type-check in Haskell; the valid half is ported
      let s = C.nlpsolWith "mysolver" "ipopt" (Map.fromList [("x", x), ("f", x * x)])
                (Map.fromList [("ipopt", VDict (Map.fromList [("acceptable_tol", VInt 1)]))])
      _ <- evaluate (Function.nIn s)
      ok
  , test "Typemaps.issue_3214" $ do
      assertThrows "" (return $! DM.size1 (DM.new [-1.0, 0.0 :: Double] - dense [[0.1, 0.0]]))
      checkArray (DM.new [-1.0, 0.0 :: Double] - DM.new [0.1, 0.0 :: Double]) (DM.new [-1.1, 0 :: Double])
  , test "Typemaps.buglonglong" $ do
      x <- SX.sym "x"
      _ <- evaluate (C.jacobian (x / 1.458151064450277e-12) x :: SX)
      ok
  , test "Typemaps.issue273" $ do
      state <- SX.symMat"H_body_world" 6 6
      let st i = state !. (C.ix i, 0)
          [s0, s1, s2] = map st [0, 1, 2]
          h = [ [cos s2 * cos s1, -sin s2 * cos s1, sin s1, st 3]
              , [sin s0 * sin s1 * cos s2 + sin s2 * cos s0, -sin s0 * sin s2 * sin s1 + cos s0 * cos s2, -sin s0 * cos s1, st 4]
              , [sin s0 * sin s2 - sin s1 * cos s0 * cos s2, sin s0 * cos s2 + sin s2 * sin s1 * cos s0, cos s0 * cos s1, st 5]
              , [0, 0, 0, 1] ]
          m = C.blockcat h :: SX
      print m
      assertEqual "size" (4, 4) (SX.size1 m, SX.size2 m)
  , test "Typemaps.int64_exact" $ do
      -- casadi_int is 64 bits: Int round-trips exactly beyond 2^53
      let big = 2 ^ (53 :: Int) + 1 :: Int
          top = maxBound :: Int
          v = Options.sanitize (Map.fromList [("v", C.toValue [big, top, -top]), ("s", VInt top)])
      assertEqual "int vector" (show (C.toValue [big, top, -top])) (show (v Map.! "v"))
      assertEqual "int" (show (VInt top)) (show (v Map.! "s"))
      ser <- StringSerializer.new
      StringSerializer.pack ser [big, top, -top]
      -- WART: DeserializerBase.unpack (GenericType result by reference) has no Haskell mapping, so no round trip
      _ <- StringSerializer.encode ser
      ok
  ]
