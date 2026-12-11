{-# LANGUAGE RankNTypes #-}
-- | Port of test/dotnet/SXTest.cs (test/python/sx.py)
-- Dropped: slicing (skipped in Python too, #1436), is_equal with depth (not implemented in Python either),
-- codegen (needs a compiler: slow), and the tests of Python operators (+= on references).
module SXTest (tests) where

import CasadiTest
import System.IO.Unsafe (unsafePerformIO)
import qualified Casadi as C
import qualified Casadi.DM as DM
import qualified Casadi.SX as SX
import qualified Casadi.MX as MX
import qualified Casadi.Function as Function
import qualified Casadi.Sparsity as Sparsity
import qualified Casadi.GlobalOptions as GlobalOptions
import Casadi (DM, SX, MX, (!), (.<), (.<=), (.>=), (.>), (.==), (./=), (*^), (^*))
import qualified Data.Map.Strict as Map
import Casadi.Matrix (Matrix)
import Control.Monad (forM_, when, unless)

-- | A unary operation: symbolic, and its numeric reference
data Unary = Unary String (SX -> SX) (Double -> Double) Bool

-- Elementwise operations of sx.py's pool; True: skipped on structural zeros (0^0, 0^-2)
pool :: [Unary]
pool =
  [ Unary "sqrt" sqrt sqrt False
  , Unary "sin" sin sin False
  , Unary "cos" cos cos False
  , Unary "tan" tan tan False
  , Unary "abs" abs abs False
  , Unary "sign" signum signum False
  , Unary "arctan" atan atan False
  , Unary "arcsin" asin asin False
  , Unary "arccos" acos acos False
  , Unary "exp" exp exp False
  , Unary "log" log log False
  , Unary "x^0" (** 0) (** 0) True
  , Unary "^1" (** 1) (** 1) False
  , Unary "^-2" (** (-2)) (** (-2)) True
  , Unary "^0.3" (** 0.3) (** 0.3) False
  , Unary "floor" C.floor (fromIntegral . (floor :: Double -> Integer)) False
  , Unary "ceil" C.ceil (fromIntegral . (ceiling :: Double -> Integer)) False
  , Unary "log1p" C.log1p (\v -> log (1 + v)) False
  , Unary "expm1" C.expm1 (\v -> exp v - 1) False
  ]

-- The derivatives, as the reference diagonal of the Jacobian
jpool :: [Unary]
jpool =
  [ Unary "sqrt" sqrt (\v -> 1 / (2 * sqrt v)) False
  , Unary "sin" sin cos False
  , Unary "abs" abs signum False
  , Unary "sign" signum (* 0) False
  , Unary "cos" cos (negate . sin) False
  , Unary "tan" tan (\v -> 1 / cos v ** 2) False
  , Unary "arctan" atan (\v -> 1 / (v * v + 1)) False
  , Unary "arcsin" asin (\v -> 1 / sqrt (1 - v * v)) False
  , Unary "arccos" acos (\v -> -1 / sqrt (1 - v * v)) False
  , Unary "exp" exp exp False
  , Unary "log" log recip False
  , Unary "x^0" (** 0) (const 0) False
  , Unary "^1" (** 1) (const 1) False
  , Unary "^-2" (** (-2)) (\v -> -2 / v ** 3) False
  , Unary "^0.3" (** 0.3) (\v -> 0.3 / v ** 0.7) False
  , Unary "log1p" C.log1p (\v -> 1 / (1 + v)) False
  , Unary "expm1" C.expm1 exp False
  ]

-- | A binary operation: generic (SX and DM), and its numeric reference on dense rows
data Binary = Binary String (forall m. Matrix m => m -> m -> m) ([[Double]] -> [[Double]] -> [[Double]])

elementwise :: (Double -> Double -> Double) -> [[Double]] -> [[Double]] -> [[Double]]
elementwise f = zipWith (zipWith f)

matrixBinaryPool :: [Binary]
matrixBinaryPool =
  [ Binary "Matrix+Matrix" (+) (elementwise (+))
  , Binary "Matrix-Matrix" (-) (elementwise (-))
  , Binary "Matrix*Matrix" (*) (elementwise (*))
  , Binary "fmax" C.fmax (elementwise max)
  , Binary "fmin" C.fmin (elementwise min)
  , Binary "hypot" C.hypot (elementwise (\u v -> sqrt (u * u + v * v)))
  , Binary "dot(Matrix,Matrix.T)" (\a b -> C.mtimes a (C.transpose b)) (\a b -> [[sum (zipWith (*) r s) | s <- b] | r <- a])
  ]

callDM :: Function.Function -> [DM] -> IO [DM]
callDM f xs = C.orThrow (Function.call f xs)

-- | f(x) for symbolic inputs x, as a dense DM, compared with the reference
evalCheck :: String -> [SX] -> DM -> [SX] -> [DM] -> (Function.Function -> Function.Function) -> IO ()
evalCheck name yt yr xs x0 fmod = do
  let f = fmod (Function.new "f" xs yt)
      fin = [if i < length x0 then x0 !! i else 0 | i <- [0 .. Function.nIn f - 1]]
  out <- callDM f fin
  checkArrayTol 1e-10 name (C.densify (head out)) yr

-- | Column-major application of a pool entry, or the diagonal Jacobian of it
poolCheck :: [Unary] -> SX -> DM -> String -> (Function.Function -> Function.Function) -> Maybe DM -> Bool -> Bool -> IO ()
poolCheck p x x0 name fmod setx0 excludeNozero jac =
  forM_ p $ \(Unary opname cas num nozero) -> unless (excludeNozero && nozero) $ do
    let a = fullDM x0
        n1 = length a
        n2 = length (head a)
        colmajor = [a !! i !! j | j <- [0 .. n2 - 1], i <- [0 .. n1 - 1]]
        n = n1 * n2
        r
          | jac = DM.new [[if k == l then num (colmajor !! k) else 0 | l <- [0 .. n - 1]] | k <- [0 .. n - 1]]
          | otherwise = DM.new [[num (a !! i !! j) | j <- [0 .. n2 - 1]] | i <- [0 .. n1 - 1]]
    evalCheck (name ++ ":" ++ opname) [cas x] r [x] [maybe x0 id setx0] fmod

binaryPoolCheck :: SX -> SX -> DM -> DM -> DM -> DM -> String -> IO ()
binaryPoolCheck x y x0 y0 setx0 sety0 name =
  forM_ matrixBinaryPool $ \(Binary opname cas num) ->
    evalCheck (name ++ ":" ++ opname) [cas x y] (DM.new (num (fullDM x0) (fullDM y0))) [x, y] [setx0, sety0] id

-- | The Jacobian of output j w.r.t. input i through factory, as helpers.py's old jacobian
jacobianOld :: Function.Function -> Int -> Int -> Function.Function
jacobianOld f i j =
  Function.factory f (Function.name f ++ "_jac") (Function.nameIn f)
    (("jac:" ++ Function.nameOut f !! j ++ ":" ++ Function.nameIn f !! i) : Function.nameOut f)

-- | The symbolic Jacobian of output 0 w.r.t. input 0, via callSymbolic
jacSym :: [SX] -> Function.Function -> Function.Function
jacSym xs f = Function.new "J" xs [C.jacobian (head (Function.callSymbolic f xs) :: SX) (head xs)]

dmFrom :: [[Double]] -> DM
dmFrom = DM.new

col :: [Double] -> DM
col = DM.new

-- | The bools of which_depends against 0/1 entries
assertBools :: String -> [Bool] -> [Int] -> IO ()
assertBools what actual expected = assertEqual what (map (/= 0) expected) actual

-- A global option, read once
{-# NOINLINE simplificationOnTheFly #-}
simplificationOnTheFly :: Bool
simplificationOnTheFly = unsafePerformIO GlobalOptions.getSimplificationOnTheFly

x0SX :: DM
x0SX = dmFrom [[0.738, 0.2], [0.1, 0.39], [0.99, 0.999999]]

y0SX :: DM
y0SX = dmFrom [[1.738, 0.6], [0.7, 12], [0, -6]]

tests :: [Test]
tests =
  [ test "SX.equivalence" $ do
      g <- newRng 1
      x <- SX.sym "x"
      y <- SX.sym "y"
      forM_ [(C.log1p x, log (x + 1)), (C.expm1 x, exp x - 1), (C.hypot x y, sqrt (x ** 2 + y ** 2))] $ \(a, b) ->
        checkFunction g (Function.new "f" [x, y] [a]) (Function.new "equiv_f" [x, y] [b]) [1.3, 1.7]
  , test "SX.scalarSX" $ do
      x <- SX.sym "x"
      poolCheck pool x 0.738 "scalarSX" id Nothing False False
  , test "SX.gradient" $ do
      x <- SX.sym "x"
      let p = 3 :: Int
          y = x ** fromIntegral p
      evalCheck "jacobian" [C.jacobian y x] (fromIntegral p) [x] [1] id
      let yn = iterate (`C.jacobian` x) y !! p
      evalCheck "recursive jacobian" [yn] (fromIntegral (product [1 .. p])) [x] [1] id
  , test "SX.gradient2" $ do
      x <- SX.sym "x"
      p <- SX.sym "p"
      let y = x ** p
      evalCheck "jacobian" [C.jacobian y x] 3 [x, p] [1, 3] id
      let yn = iterate (`C.jacobian` x) y !! 3
      evalCheck "jacobian" [yn] 6 [x, p] [1, 3] id
  , test "SX.SXJacobian" $ do
      x <- SX.sym "x"
      poolCheck jpool x (dmFrom [[0.738]]) "SX unary operations, jacobian" (\f -> jacobianOld f 0 0) Nothing False True
  , test "SX.SXJac" $ do
      x <- SX.sym "x"
      poolCheck jpool x (dmFrom [[0.738]]) "SX unary operations, jac" (jacSym [x]) Nothing False True
  , test "SX.SXJacobians" $ do
      x <- SX.symVec"x" 3
      poolCheck jpool x (col [0.738, 0.9, 0.3]) "SX unary operations, jacobian" (\f -> jacobianOld f 0 0) Nothing False True
  , test "SX.SXJacobians2" $ do
      x <- SX.symMat"x" 1 3
      poolCheck jpool x (dmFrom [[0.738, 0.9, 0.3]]) "SX unary operations, jacobian" (\f -> jacobianOld f 0 0) Nothing False True
  , test "SX.SX" $ do
      x <- SX.symMat"x" 3 2
      poolCheck pool x x0SX "SX" id Nothing False False
      x3 <- SX.symMat"x" 3 3
      let a = [[0.738, 0.2, 0.3], [0.1, 0.39, -6], [0.99, 0.999999, -12]]
          e i j = a !! i !! j
          det_ = e 0 0 * (e 1 1 * e 2 2 - e 1 2 * e 2 1) - e 0 1 * (e 1 0 * e 2 2 - e 1 2 * e 2 0) + e 0 2 * (e 1 0 * e 2 1 - e 1 1 * e 2 0)
          invr = [[(e ((j + 1) `mod` 3) ((i + 1) `mod` 3) * e ((j + 2) `mod` 3) ((i + 2) `mod` 3) - e ((j + 1) `mod` 3) ((i + 2) `mod` 3) * e ((j + 2) `mod` 3) ((i + 1) `mod` 3)) / det_ | j <- [0 .. 2]] | i <- [0 .. 2]]
      evalCheck "det(SX)" [C.det x3] (DM.new det_) [x3] [dmFrom a] id
      evalCheck "inv(SX)" [C.inv x3] (dmFrom invr) [x3] [dmFrom a] id
  , test "SX.SXSparse" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      z <- SX.sym "z"
      let sp = Sparsity.fromCcs 4 3 [0, 2, 2, 3] [1, 2, 1]
          xs = SX.newWith sp (C.vcat [x, y, z])
          x0 = DM.newWith sp (col [0.738, 0.1, 0.99])
      poolCheck pool xs (C.densify x0) "SX" id (Just x0) True False
  , test "SX.SXbinary" $ do
      x <- SX.symMat"x" 3 2
      y <- SX.symMat"x" 3 2
      binaryPoolCheck x y x0SX y0SX x0SX y0SX "SX"
      assertThrows "" (return $! (C.mtimes x y :: SX))
  , test "SX.SXbinary_diff" $ do
      x <- SX.symMat"x" 4 2
      y <- SX.symMat"x" 4 2
      dx <- SX.symMat"x" 4 2
      dy <- SX.symMat"x" 4 2
      g <- newRng 0
      let x0 = dmFrom [[0.738, 0.2], [0.1, 0.39], [0.99, 0.999999], [1, 2]]
          y0 = dmFrom [[1.738, 0.6], [0.7, 12], [0, -6], [1, 2]]
      forM_ matrixBinaryPool $ \(Binary name cas _) -> do
        let f = Function.new "f" [x, y] [cas x y]
            fxy = C.apply1 f [x, y]
            df = Function.new "f" [x, y, dx, dy] [C.jtimes fxy x dx + C.jtimes fxy y dy]
            eps = 1e-7
        dx0 <- randDM g 4 2
        dy0 <- if name == "fmin" || name == "fmax" then return dx0 else randDM g 4 2
        let experiment = (C.apply1 f [x0 + dx0 * C.fromDouble eps, y0 + dy0 * C.fromDouble eps] - C.apply1 f [x0, y0]) / C.fromDouble eps
        checkArrayTol 0.5e-4 name (C.apply1 df [x0, y0, dx0, dy0]) experiment
  , test "SX.DMbinary" $ do
      let a = C.vcat [x0SX, y0SX] :: DM
          a0 = a ! 0
          a1 = a ! 1
      forM_ matrixBinaryPool $ \(Binary name cas num) ->
        checkArrayTol 1e-10 name (cas a0 a1) (DM.new (num (fullDM a0) (fullDM a1)))
  , test "SX.SXbinarySparse" $ do
      [x, y, z, x2, y2, z2] <- mapM SX.sym ["x", "y", "z", "x2", "y2", "z2"]
      let spx = Sparsity.fromCcs 4 3 [0, 2, 2, 3] [1, 2, 1]
          spy = Sparsity.fromCcs 4 3 [0, 2, 2, 3] [0, 2, 3]
          xx = SX.newWith spx (C.vcat [x, y, z])
          yy = SX.newWith spy (C.vcat [x2, z2, y2])
          x0 = DM.newWith spx (col [0.738, 0.1, 0.99])
          y0 = DM.newWith spy (col [1.738, 0.7, -6])
      binaryPoolCheck xx yy (C.densify x0) (C.densify y0) x0 y0 "SX"
      assertThrows "" (return $! (C.mtimes xx yy :: SX))
  , test "SX.SX1" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      let f = Function.new "f" [C.vcat [x, y]] [C.vcat [x + y, x * y, x ** 2 + y ** 3]]
          l = col [2, 3]
      out <- callDM f [l]
      checkList "f" 1e-10 [2 + 3, 2 * 3, 2 * 2 + 3 * 3 * 3] (head out)
      let j = jacobianOld f 0 0
      jout <- callDM j (l : replicate (Function.nIn j - 1) 0)
      checkArray (head jout) (dmFrom [[1, 1], [3, 2], [4, 27]])
  , test "SX.SX2" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      let f0 = 3 - sin (x * x) - y
          f1 = sqrt y * x
      assertEqual "SX representation" (if simplificationOnTheFly then "((3-sin(sq(x)))-y)" else "((3-sin((x*x)))-y)") (SX.str f0)
      assertEqual "SX representation" "(sqrt(y)*x)" (SX.str f1)
      let fcn = Function.new "fcn" [C.vcat [x, y]] [C.vcat [f0, f1]]
      assertEqual "Function representation" "fcn:(i0[2])->(o0[2]) SXFunction" (show fcn)
      out <- callDM fcn [col [2, 3]]
      checkList "fcn" 1e-10 [3 - sin (2 * 2) - 3, sqrt 3 * 2] (head out)
  , test "SX.const_folding_on_the_fly" $ do
      x <- SX.sym "x"
      forM_ [(a, b) | a <- [2, 7], b <- [2, 7 :: Double]] $ \(a, b) -> do
        let r = (a * b) *^ x
        assertEqual "a*(b*x)" (SX.str r) (SX.str (a *^ (b *^ x)))
        assertEqual "b*x*a" (SX.str r) (SX.str ((b *^ x) ^* a))
  , test "SX.SX_func" $ do
      y <- SX.symMat"y" 2 3
      let f = Function.new "f" [y] [y]
      assertEqual "size_in" (2, 3) (Function.sizeIn f 0)
      assertEqual "size_out" (2, 3) (Function.sizeOut f 0)
  , test "SX.SXbool" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      let f = Function.new "f" [C.vcat [x, y]] [C.vcat [C.logicAnd x y, C.logicOr x y, C.logicNot x :: SX]]
      forM_ [(t1, t2) | t1 <- [False, True], t2 <- [False, True]] $ \(t1, t2) -> do
        let b v = if v then 1 else 0
        out <- callDM f [col [b t1, b t2]]
        checkList ("bool" ++ show (t1, t2)) 1e-10 [b (t1 && t2), b (t1 || t2), b (not t1)] (head out)
  , test "SX.not_not" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      let f = Function.new "f" [x] [C.logicNot (C.logicNot x :: SX)]
      checkArray (C.apply1 f [3]) 1
      checkArray (C.apply1 f [0]) 0
      forM_ [x .< y, x .<= y, x .== y, x ./= y, C.logicNot x, C.logicAnd x y, C.logicOr x y] $ \b ->
        assertBool ("not not " ++ SX.str b) (C.isEqual (C.logicNot (C.logicNot b :: SX) :: SX) b)
      assertBool "not not x /= x" (not (C.isEqual (C.logicNot (C.logicNot x :: SX) :: SX) x))
  , test "SX.is_nonnegative_binary" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      forM_ [x .< y, x .<= y, x .== y, x ./= y, C.logicAnd x y, C.logicOr x y, C.hypot x y, sqrt x] $ \e ->
        assertBool ("abs(" ++ SX.str e ++ ")") (C.isEqual (abs e) e)
      forM_ [x + y, x * y, x - y] $ \e -> assertBool ("abs(" ++ SX.str e ++ ")") (not (C.isEqual (abs e) e))
  , test "SX.chained_inequality_kept" $ do
      y <- SX.sym "y"
      forM_ [0 .<= (y .<= 1), (1 .>= y) .>= 0] $ \e -> do
        assertBool "not constant" (not (SX.isConstant e))
        let f = Function.transformPasses (Function.new "f" [y] [e]) [[C.VString "simplify", C.VInt 0, C.VString "ref_count"]]
        assertBool "one" (SX.isOne (head (Function.callSymbolic f [y])))
  , test "SX.and_zero" $ do
      xs <- SX.sym "x"
      assertBool "x and 0" (SX.isZero (C.logicAnd xs (0 :: SX)))
      assertBool "0 and x" (SX.isZero (C.logicAnd (0 :: SX) xs))
      xm <- MX.sym "x"
      assertBool "MX x and 0" (MX.isZero (C.logicAnd xm (0 :: MX)))
      assertBool "MX 0 and x" (MX.isZero (C.logicAnd (0 :: MX) xm))
      assertBool "0 and 0" (SX.isZero (C.logicAnd (0 :: SX) (0 :: SX)))
  , test "SX.SXineq" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      let f = Function.new "f" [C.vcat [x, y]] [C.vcat [x .< y, x .<= y, x .>= y, x .== y, x ./= y]]
          vals = [-10, 0.1, 0, 1, 10]
          b v = if v then 1 else 0
      forM_ [(t1, t2) | t1 <- vals, t2 <- vals] $ \(t1, t2) -> do
        out <- callDM f [col [t1, t2]]
        checkList ("ineq" ++ show (t1, t2)) 1e-10 [b (t1 < t2), b (t1 <= t2), b (t1 >= t2), b (t1 == t2), b (t1 /= t2)] (head out)
  , test "SX.SX_func2" $ do
      x <- SX.sym "x"
      _ <- return $! (C.simplify x :: SX)
      let i = C.transpose (C.transpose (2.3 :: DM)) :: DM
      assertEqual "shape" (1, 1) (DM.size1 i, DM.size2 i)
      assertBool "not empty" (not (SX.isEmpty (2.3 :: SX)))
      let j = C.transpose (C.transpose x) :: SX
      assertEqual "shape" (1, 1) (SX.size1 j, SX.size2 j)
  , test "SX.eval" $ do
      x <- SX.symMat"x" 2 2
      y <- SX.symMat"y" 2 2
      let f = Function.new "f" [x, y] [x * y]
      _ <- return $! length (C.apply f [x, y])
      ok
  , test "SX.symbolcheck" $
      assertThrows "" (return $! Function.new "f" [0 :: SX] [0 :: SX])
  , test "SX.sparseconstr" $ do
      checkArray (C.densify (DM.onesSparsity (Sparsity.lower 3))) (dmFrom [[1, 0, 0], [1, 1, 0], [1, 1, 1]])
      checkArray (C.densify (DM.onesSparsity (Sparsity.diag 3))) (dmFrom [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
  , test "SX.subsassignment" $ do
      g <- newRng 2
      xd <- randDM g 3 4
      let xn = fullDM xd
          cols = [2, 4, 5, 6]
          y1 = C.modify (DM.newWith 7 8) $ \m -> C.writeAt2 m 0 0 12
          z1 = [[if (i, j) == (0, 0) then 12 else 0 | j <- [0 .. 7 :: Int]] | i <- [0 .. 6 :: Int]]
      checkArray y1 (dmFrom z1)
      let y2 = C.modify y1 $ \m -> DM.setWith m xd (C.range 1 4) (C.list cols)
          z2 = [[maybe (z1 !! i !! j) id (lookup (i, j) [((1 + a, cols !! b), xn !! a !! b) | a <- [0 .. 2], b <- [0 .. 3]]) | j <- [0 .. 7]] | i <- [0 .. 6]]
      checkArray y2 (dmFrom z2)
      let kl = [2, 4, 5, 8]
          sp = DM.sparsity y2
          srow = Sparsity.row sp
          scol = Sparsity.getCol sp
          y3 = C.modify y2 $ \m -> DM.setNz m 1 (C.list kl)
          z3 = [[if (i, j) `elem` [(srow !! k, scol !! k) | k <- kl] then 1 else z2 !! i !! j | j <- [0 .. 7]] | i <- [0 .. 6]]
      checkArray y3 (dmFrom z3)
      let y4 = C.modify y3 $ \m -> DM.setNz m (col (map fromIntegral kl)) (C.list kl)
          z4 = [[maybe (z3 !! i !! j) fromIntegral (lookup (i, j) [((srow !! k, scol !! k), k) | k <- kl]) | j <- [0 .. 7]] | i <- [0 .. 6]]
      checkArray y4 (dmFrom z4)
  , test "SX.substitute" $ do
      unless simplificationOnTheFly (skip "no simplification on the fly")
      x <- SX.sym "x"
      y <- SX.sym "y"
      let z = cos x * y
      assertBool "depends on y" (C.dependsOn z y)
      assertBool "depends on x" (C.dependsOn z x)
      let w = C.substitute z x (0 :: SX) :: SX
      assertBool "symbolic" (SX.isSymbolic w)
      assertBool "depends on y" (C.dependsOn w y)
      assertBool "not on x" (not (C.dependsOn w x))
      assertBool "w == y" (C.isEqual w y)
      let r = w - y
      assertBool "not symbolic" (not (SX.isSymbolic r))
      assertBool "zero" (SX.isZero r)
      assertEqual "to_double" 0 (SX.toDouble r)
      y2 <- SX.symVec"y" 2
      let y2' = C.substitute (y2 + 6) y2 (0 :: SX) :: SX
      assertEqual "y2[0]" 6 (SX.toInt (y2' ! 0))
      assertEqual "y2[1]" 6 (SX.toInt (y2' ! 1))
  , test "SX.primitivefunctions" $ do
      x <- SX.sym "x"
      let nums = [-2, -1.5, -1, -0.5, -0.25, 0, 0.25, 0.5, 1, 1.5, 2]
          prim :: String -> (SX -> SX) -> [Double] -> IO ()
          prim name fun ref = do
            let f = Function.new "f" [x] [fun x]
            forM_ (zip nums ref) $ \(v, r) -> do
              out <- callDM f [DM.new v]
              assertEqual (name ++ "(" ++ show v ++ ")") r (head (DM.nonzeros (head out)))
      prim "sign" signum [-1, -1, -1, -1, -1, 0, 1, 1, 1, 1, 1]
      prim "heaviside" C.heaviside [0, 0, 0, 0, 0, 0.5, 1, 1, 1, 1, 1]
      prim "ramp" C.ramp [0, 0, 0, 0, 0, 0, 0.25, 0.50, 1, 1.5, 2]
      prim "rectangle" C.rectangle [0, 0, 0, 0.5, 1, 1, 1, 0.5, 0, 0, 0]
      prim "triangle" C.triangle [0, 0, 0, 0.5, 0.75, 1, 0.75, 0.5, 0, 0, 0]
  , test "SX.taylor" $ do
      x <- SX.sym "x"
      when simplificationOnTheFly $ assertBool "taylor(sin(x), x) == x" (C.isEqual (C.taylor (sin x) x :: SX) x)
      a <- SX.sym "a"
      let a_ = 0.13
          x_ = 0.15
          d = x_ - a_
          check :: SX -> Double -> IO ()
          check e r = do
            out <- callDM (Function.new "f" [x, a] [e]) [DM.new x_, DM.new a_]
            assertNear "taylor" 1e-10 r (head (DM.nonzeros (head out)))
      check (C.taylorWith (sin x) x a 0) (sin a_)
      check (C.taylorWith (sin x) x a 1) (sin a_ + cos a_ * d)
      check (C.taylorWith (sin x) x a 2) (sin a_ + cos a_ * d - (sin a_ * d * d) / 2)
      check (C.taylorWith (sin x) x a 3) (sin a_ + cos a_ * d - (sin a_ * d * d) / 2 - (cos a_ * d * d * d) / 6)
      let m = C.blockcat [[a * sin x, a * cos x], [exp (a * x), a * x ** 2], [cos x, 0]] :: SX
          g = Function.new "f" [x, a] [C.taylor m x :: SX]
      out <- callDM g [DM.new x_, DM.new a_]
      checkArrayTol 1e-10 "taylor on dense matrices" (head out) (dmFrom [[x_ * a_, a_], [1 + a_ * x_, 0], [1, 0]])
  , test "SX.null" $ do
      x <- SX.sym "x"
      let f = Function.new "f" [x] [x ** 2, SX.newWith 0 0]
      out <- callDM f [0]
      assertBool "empty" (DM.isEmpty (out !! 1))
      let f2 = Function.new "f" [x, SX.newWith 0 0] [x ** 2, SX.newWith 0 0]
      out2 <- callDM f2 [0, 0]
      assertBool "empty" (DM.isEmpty (out2 !! 1))
      forM_ [SX.newWith 0 0, SX.newWith 0 1, SX.newWith 1 0] $ \e ->
        assertBool "empty" (SX.isEmpty (Function.callSymbolic f2 [x, e] !! 1))
  , test "SX.mtaylor" $ do
      [x, y, a, b] <- mapM SX.sym ["x", "y", "a", "b"]
      let (a_, x_, b_, y_) = (0.13, 0.15, 0.73, 0.75)
          xy = C.vcat [x, y] :: SX
          ab = C.vcat [a, b] :: SX
          check :: SX -> Double -> IO ()
          check e r = do
            out <- callDM (Function.new "f" [xy, ab] [e]) [col [x_, y_], col [a_, b_]]
            assertNear "mtaylor" 1e-10 r (head (DM.nonzeros (head out)))
          s = sin (a_ + b_)
          c = cos (a_ + b_)
          dx = x_ - a_
          dy = y_ - b_
          ex = sin (x + y)
          sol2 = s + (c * dx + c * dy) - (s * dx * dx + 2 * s * dy * dx + s * dy * dy) / 2
          sol3 = sol2 - (c * dx ** 3 + 3 * c * dy * dx * dx + 3 * c * dy * dy * dx + c * dy ** 3) / 6
          sol3b = (-2 * s * dx * dy - s * dx * dx) / 2 + c * dy - (c * dx ** 3) / 6 + c * dx + s
      -- WART: mtaylor(ex, x, a, order) is out of reach (plain: 3 arguments, With: 5); order contributions [1, 1] are its default
      check (C.mtaylorWith ex xy ab 0 [1, 1]) s
      check (C.mtaylorWith ex xy ab 1 [1, 1]) (s + (c * dx + c * dy))
      check (C.mtaylorWith ex xy ab 2 [1, 1]) sol2
      check (C.mtaylorWith ex xy ab 3 [1, 1]) sol3
      check (C.mtaylorWith ex xy ab 3 [1, 2]) sol3b
      check (C.mtaylorWith ex xy (C.vcat [0, 0 :: SX]) 4 [1, 2]) ((-3 * x_ * x_ * y_ - x_ ** 3) / 6 + y_ + x_)
  , test "SX.evalchecking" $ do
      x <- SX.symMat"x" 1 5
      y <- SX.symMat"y" 1 3
      z <- SX.symVec"z" 5
      q <- SX.symMat"z" 1 6
      let f = Function.new "f" [x] [x ** 2]
      assertThrows "" (return $! length (Function.callSymbolic f [y] :: [SX]))
      assertThrows "" (return $! length (Function.callSymbolic f [q] :: [SX]))
      _ <- return $! length (Function.callSymbolic f [z] :: [SX])
      ok
  , test "SX.indexinglimits" $ do
      y <- SX.symVec"y" 3
      assertThrows "" (return $! (y ! C.list [0, 5]))
      a <- SX.sym "a"
      assertThrows "" (return $! C.modify y (\m -> C.writeAt m (C.list [0, 5]) a))
      _ <- return $! (y ! C.list [0, 2])
      _ <- return $! C.modify y (\m -> C.writeAt m (C.list [0, 2]) a)
      ok
  , test "SX.SXsimplifications" $ do
      unless simplificationOnTheFly (skip "no simplification on the fly")
      x <- SX.sym "x"
      y0 <- SX.sym "x"
      let ops :: [SX -> SX]
          ops =
            [ \v -> let y = 0.5 * v in y + y
            , \v -> let y = v / 2 in y + y
            , \v -> let y = v * 0.5 in y + y
            , \v -> let y = v * v in -y / y * (-v)
            , \v -> -(v * v) / (v * v) * (-v)
            , \v -> let y = v * v in y / (-y) * (-v)
            , \v -> let y = v * v in -y / (-y) * v
            , \v -> v - v + v
            , \v -> v * v - v * v + v
            , \v -> 4 * (0.25 * v)
            , \v -> 4 * (v * 0.25)
            , \v -> 0.25 * v * 4
            , \v -> v * 0.25 * 4
            , \v -> 4 * v / 4
            , \v -> 4 * (v / 4)
            , \v -> v / 4 / 0.25
            , \v -> v * ((4 / v) * v / 4)
            , \v -> v * (v * (2 / v) / 2)
            , \v -> v * ((2 * v) / v / 2)
            , \v -> v * (v / (2 * v) * 2)
            , \v -> v + 0
            , \v -> 0 + v
            , \v -> v - 0
            , \v -> 0 - (-v)
            , \v -> v * 1
            , \v -> 1 * v
            , \v -> 1 * (v * 1)
            , \v -> 1 * v * 1
            , \v -> 0.5 * v + 0.5 * v
            , \v -> v / 2 + v / 2
            , \v -> v * 0.5 + 0.5 * v
            , \v -> 4 - 4 + v
            , \v -> v + y0 - (y0 + v) + v
            , \v -> v * y0 - y0 * v + v
            , \v -> -v - (-v) + v
            ]
      forM_ (zip [0 :: Int ..] ops) $ \(k, op) -> do
        let y = op x
        out <- callDM (Function.new "f" [x] [y]) [0.3]
        checkArrayTol 1e-10 ("simplifications " ++ show k) (head out) (C.evalf (op 0.3))
        assertEqual ("simplified " ++ show k) "x" (SX.str y)
        let yn = op (-x)
        outn <- callDM (Function.new "f" [x] [yn]) [0.3]
        checkArrayTol 1e-10 ("simplifications " ++ show k) (head outn) (C.evalf (op (-0.3)))
        assertEqual ("simplified -x " ++ show k) "(-x)" (SX.str yn)
  , test "SX.truth" $ do
      x <- SX.sym "x"
      assertThrows "" (return $! SX.nonzero x)
      assertThrows "" (return $! SX.nonzero (x .> 0))
      assertBool "1" (SX.nonzero (1 :: SX))
      assertBool "0" (not (SX.nonzero (0 :: SX)))
      assertBool "0.2" (SX.nonzero (0.2 :: SX))
      assertBool "-0.2" (SX.nonzero (-0.2 :: SX))
      assertThrows "" (return $! SX.nonzero (SX.new [2, 3 :: Double]))
  , test "SX.if_else" $ do
      x <- SX.sym "x"
      let f = Function.new "f" [x] [C.ifElse x (1 :: SX) (2 :: SX) :: SX]
      checkArray (C.apply1 f [1]) 1
      checkArray (C.apply1 f [0]) 2
      let g = Function.new "f" [x] [C.ifElse (x .> 1) (x ** 2) (x ** 3) :: SX]
      checkArrayTol 1e-10 "if_else sens" (C.apply1 g [2.1]) (DM.new (2.1 ** 2 :: Double))
      checkArrayTol 1e-10 "if_else sens" (C.apply1 g [-2.1]) (DM.new ((-2.1) ** 3 :: Double))
  , test "SX.is_regular" $ do
      x <- SX.sym "x"
      let inf = 1 / 0 :: Double
      assertBool "0" (SX.isRegular (0 :: SX))
      assertBool "inf" (not (SX.isRegular (SX.new inf)))
      assertBool "[0,1]" (SX.isRegular (SX.new [0, 1 :: Double]))
      assertBool "[0,inf]" (not (SX.isRegular (SX.new [0, inf])))
      assertBool "[x,inf]" (not (SX.isRegular (C.vcat [x, SX.new inf])))
      assertThrows "" (return $! SX.isRegular (C.vcat [x, x]))
  , test "SX.symvar" $ do
      [a, b, c] <- mapM SX.sym ["a", "b", "c"]
      let w = C.symvar (cos (a * b) + c) :: [SX]
      assertEqual "count" 3 (length w)
      when simplificationOnTheFly $
        forM_ (zip w [a, b, c]) $ \(u, v) -> assertBool "symvar order" (C.isEqual u v)
  , test "SX.poly_coeff" $ do
      [x, a, c] <- mapM SX.sym ["x", "a", "c"]
      let p = C.polyCoeff (12 * x ** 4 + x ** 2 + a * x + c) x :: SX
      forM_ (zip [0 ..] [12, 0, 1, a, c]) $ \(i, e) -> assertBool ("coefficient " ++ show (i :: Int)) (C.isEqual (p ! C.ix i) e)
      let q = C.polyCoeff ((x - a) * (x + a)) x :: SX
      assertBool "x^2" (C.isEqual (q ! 0) (1 :: SX))
      assertBool "x" (C.isEqual (q ! 1) (0 :: SX))
  , test "SX.poly_roots" $ do
      let rootsOf :: Int -> [Double] -> IO DM
          rootsOf n coeffs = do
            p <- SX.symVec"p" n
            out <- callDM (Function.new "f" [p] [C.polyRoots p :: SX]) [col coeffs]
            return (head out)
      r1 <- rootsOf 2 [2, 7]
      checkArray r1 (col [-7 / 2])
      p <- SX.symVec"p" 2
      r2 <- callDM (Function.new "f" [p] [C.polyRoots (C.vcat [p, 0 :: SX]) :: SX]) [col [2, 7]]
      checkArray (head r2) (col [-7 / 2, 0])
      r3 <- rootsOf 3 [1.13, 7, 3]
      let d = 7 ** 2 - 4 * 1.13 * 3
      checkArray r3 (col [(-7 - sqrt d) / 2 / 1.13, (-7 + sqrt d) / 2 / 1.13])
      r4 <- rootsOf 4 [11, 1.3, -1.7, 0.1]
      checkArrayTol 1e-5 "cubic" r4 (col [0.298028, -0.479787, 0.0635774])
      r5 <- rootsOf 5 [3, 6, -123, -126, 1080]
      checkArrayTol 1e-5 "quartic" r5 (col [5, 3, -4, -6])
  , test "SX.eig_symbolic" $ do
      x <- SX.symMat"x" 2 2
      out <- callDM (Function.new "f" [x] [C.eigSymbolic x :: SX]) [dmFrom [[2, 0.1], [0.3, 0.7]]]
      checkArrayTol 1e-5 "2x2" (head out) (col [0.67732, 2.02268])
      x5 <- SX.symVec"x" 5
      out5 <- callDM (Function.new "f" [x5] [C.eigSymbolic (C.diag x5 :: SX) :: SX]) [col [3, 7, 2, 1, 6]]
      checkArray (head out5) (col [3, 7, 2, 1, 6])
      xu <- SX.sym "x" >>= \_ -> return ()
      let _ = xu
      x3 <- SX.symMat"x" 3 3
      let x3s = C.sparsify (C.modify x3 (\m -> C.writeAt2 m 2 0 0 >> C.writeAt2 m 1 0 0)) :: SX
          f3 = Function.new "f" [x3s] [C.eigSymbolic x3s :: SX]
      out3 <- callDM f3 [DM.newWith (Function.sparsityIn f3 0) (col [1, 2, 3, 4, 5, 6, 7])]
      checkArrayTol 1e-5 "3x3 sparse" (head out3) (col [1, -0.29150, 10.29150])
  , test "SX.jacobian_empty" $ do
      x <- SX.symVec"x" 3
      let s = C.jacobian (DM.newWith 0 0) x :: SX
      assertEqual "shape" (0, 3) (SX.size1 s, SX.size2 s)
      e <- SX.symMat"x" 0 4
      let s2 = C.jacobian x e :: SX
      assertEqual "shape" (3, 0) (SX.size1 s2, SX.size2 s2)
  , test "SX.empty_SX" $ do
      let s = SX.new ([] :: [Double])
      assertEqual "shape" (0, 1) (SX.size1 s, SX.size2 s)
      x <- SX.sym "x"
      _ <- return $! (C.vcat [x, SX.new ([] :: [Double])] :: SX)
      _ <- return $! SX.newWith (Sparsity.new 3 3) (DM.new ([] :: [Double]))
      _ <- return $! SX.newWith (Sparsity.new 3 3) (DM.new [5 :: Double])
      assertThrows "fully sparse" (return $! SX.newWith (Sparsity.new 3 3) (DM.new [5, 4 :: Double]))
  , test "SX.mul_sparsity" $ do
      g <- newRng 3
      let n = 10
      x <- SX.symMat"x" n n
      y <- SX.symMat"y" n n
      xv <- randDM g n n
      yv <- randDM g n n
      let filt = Sparsity.unite (Sparsity.diag n) (Sparsity.triplet n n [1] [3])
          f = Function.new "f" [x, y] [C.mtimes x y :: SX]
          h = Function.new "g" [x, y] [C.mac x y (SX.zerosSparsity filt) :: SX]
      checkArray (DM.onesSparsity filt) (DM.onesSparsity (Function.sparsityOut h 0))
      checkArray (DM.get (C.apply1 f [xv, yv]) filt) (C.apply1 h [xv, yv])
  , test "SX.mxnulloutput" $ do
      b <- SX.symVec"x" 2
      bm <- MX.symVec"x" 2
      let f = Function.new "f" [b] [SX.newWith 5 0]
          c = C.apply1 f [bm]
          cs = C.apply1 f [b]
      assertEqual "MX shape" (5, 0) (MX.size1 c, MX.size2 c)
      assertEqual "SX shape" (5, 0) (SX.size1 cs, SX.size2 cs)
      let f0 = Function.new "f" [b] [SX.newWith 0 0]
      assertEqual "MX shape" (0, 0) (MX.size1 (C.apply1 f0 [bm]), MX.size2 (C.apply1 f0 [bm]))
      assertEqual "SX shape" (0, 0) (SX.size1 (C.apply1 f0 [b]), SX.size2 (C.apply1 f0 [b]))
  , test "SX.mxnull" $ do
      assertEqual "5x0 * 0x3" 0 (SX.nnz (C.mtimes (SX.newWith 5 0) (SX.newWith 0 3) :: SX))
      assertEqual "5x3 * 3x4" 0 (SX.nnz (C.mtimes (SX.newWith 5 3) (SX.newWith 3 4) :: SX))
  , test "SX.mxnullop" $ do
      x <- SX.symMat"x" 2 3
      let c = SX.newWith 0 0
      assertThrows "" (return $! (x + c))
      assertThrows "" (return $! (x / c))
  , test "SX.copysign_derivatives" $ do
      let derivs :: Matrix m => m -> m -> [m]
          derivs x y = let z = C.copysign x y in [C.jacobian z x, C.gradient z x, C.jtimes z x (1 `asTypeOf` x), C.jtimesWith z x (1 `asTypeOf` x) True Map.empty, C.jacobian z y]
      xs <- SX.sym "x"
      ys <- SX.sym "y"
      xm <- MX.sym "x"
      ym <- MX.sym "y"
      forM_ [("SX", Function.new "f" [xs, ys] (derivs xs ys)), ("MX", Function.new "f" [xm, ym] (derivs xm ym))] $ \(kind, f) ->
        forM_ [(x0, y0) | x0 <- [-2, 0, 2], y0 <- [-0.5, -0.0, 0.0, 0.5]] $ \(x0, y0) -> do
          -- WART: realToFrac in the runtime's Double conversion maps -0.0 to 0.0 (via Rational), so y=-0.0 fails
          let d = signum x0 * (if isNegativeZero y0 || y0 < 0 then -1 else 1)
          r <- callDM f [DM.new x0, DM.new y0]
          checkList (kind ++ " x=" ++ show x0 ++ " y=" ++ show y0) 1e-10 [d, d, d, d, 0] (C.vcat r)
  , test "SX.copysign" $ do
      x <- SX.sym "x"
      y <- SX.sym "y"
      let f = Function.new "f" [x, y] [C.copysign x y :: SX]
          inp = [(2, 0.5), (2, -0.5), (-2, 0.5), (-2, -0.5), (2, 0)]
      forM_ (zip inp [2, -2, 2, -2, 2]) $ \((a, b), r) -> checkArray (C.apply1 f [DM.new a, DM.new b]) (DM.new (r :: Double))
      let j = jacobianOld f 0 0
      forM_ (zip inp [1, -1, -1, 1, 1]) $ \((a, b), r) -> do
        out <- callDM j [DM.new a, DM.new b]
        checkArray (head out) (DM.new (r :: Double))
      let j2 = jacobianOld f 1 0
      forM_ inp $ \(a, b) -> do
        out <- callDM j2 [DM.new a, DM.new b]
        checkArray (head out) 0
  , test "SX.depends_on" $ do
      a <- SX.sym "a"
      b <- SX.sym "b"
      let ab = C.vcat [a, b] :: SX
          z = 0 :: SX
          yes, no :: String -> SX -> SX -> IO ()
          yes what e v = assertBool what (C.dependsOn e v)
          no what e v = assertBool what (not (C.dependsOn e v))
      yes "a^2, a" (a ** 2) a
      yes "a, a" a a
      no "0, a" z a
      yes "a^2, ab" (a ** 2) ab
      yes "a, ab" a ab
      no "0, ab" z ab
      yes "b^2, ab" (b ** 2) ab
      yes "b, ab" b ab
      yes "a^2+b^2, ab" (a ** 2 + b ** 2) ab
      yes "a+b, ab" (a + b) ab
      yes "[0,a], a" (C.vcat [z, a] :: SX) a
      yes "[a,0], a" (C.vcat [a, z] :: SX) a
      yes "[a^2,b^2], ab" (C.vcat [a ** 2, b ** 2] :: SX) ab
      yes "[a,0], ab" (C.vcat [a, z] :: SX) ab
      yes "[0,b], ab" (C.vcat [z, b] :: SX) ab
      yes "[b,0], ab" (C.vcat [b, z] :: SX) ab
      no "[0,0], ab" (C.vcat [z, z] :: SX) ab
  , test "SX.which_depends" $ do
      let check :: Matrix m => (String -> IO m) -> IO ()
          check sym = do
            [x, y, p, z] <- mapM sym ["x", "y", "p", "z"]
            let wd e v order tr = C.whichDependsWith e (C.vcat v) order tr
                e1 = C.vcat [0, x, y, p, 2 * p ** 3, x * y, x * p, sin x, cos y, sqrt (x + y), p * p * x, x * y * p]
            assertBools "e1 2 T" (wd e1 [x, y] 2 True) [0, 0, 0, 0, 0, 1, 0, 1, 1, 1, 0, 1]
            assertBools "e1 1 T" (wd e1 [x, y] 1 True) [0, 1, 1, 0, 0, 1, 1, 1, 1, 1, 1, 1]
            let e2 = C.vcat [x * p, x + y]
            assertBools "e2 2 F" (wd e2 [x, y, p, z] 2 False) [1, 0, 1, 0]
            assertBools "e2 1 F" (wd e2 [x, y, p, z] 1 False) [1, 1, 1, 0]
            let e3 = C.vcat [x * p, x + z * y]
            assertBools "e3 2 F" (wd e3 [x, y, p] 2 False) [1, 0, 1]
            assertBools "e3 1 F" (wd e3 [x, y, p] 1 False) [1, 1, 1]
            assertBools "e3 2 F z" (wd e3 [x, y, p, z] 2 False) [1, 1, 1, 1]
            assertBools "e3 1 F z" (wd e3 [x, y, p, z] 1 False) [1, 1, 1, 1]
            let e4 = C.vcat [sin (x + y) + p]
            assertBools "e4 2 F" (wd e4 [x, y, p, z] 2 False) [1, 1, 0, 0]
            assertBools "e4 1 F" (wd e4 [x, y, p, z] 1 False) [1, 1, 1, 0]
            let e5 = C.vcat [sin x * p ** 2, y ** 2]
            assertBools "e5 2 T" (wd e5 [x, y, p] 2 True) [1, 1]
            assertBools "e5 2 F" (wd e5 [x, y, p] 2 False) [1, 1, 1]
            let e6 = C.vcat [x ** 2 * p, y]
            assertBools "e6 2 T" (wd e6 [x, y, p] 2 True) [1, 0]
            assertBools "e6 2 F" (wd e6 [x, y, p] 2 False) [1, 0, 1]
      check SX.sym
      check MX.sym
  , test "SX.if_else_zero_sens" $ do
      g <- newRng 4
      x <- SX.sym "x"
      let a = 1 + 3 * x + sqrt (3 * x) * x + 7 * x
          b = 1 + 2 * x + sin (2 * x) * x + x
          z = C.ifElse (x .> 0) a b * x :: SX
          f = Function.new "f" [x] [z, C.jacobian z x]
          fa = Function.new "f" [x] [a * x, C.jacobian (a * x) x]
          fb = Function.new "f" [x] [b * x, C.jacobian (b * x) x]
      r <- callDM f [3]
      ra <- callDM fa [3]
      mapM_ (uncurry checkArray) (zip r ra)
      r' <- callDM f [-3]
      rb <- callDM fb [-3]
      mapM_ (uncurry checkArray) (zip r' rb)
      checkFunction g (Function.new "f" [x] [z]) (Function.new "f" [x] [a * x]) [3]
      checkFunction g (Function.new "f" [x] [z]) (Function.new "f" [x] [b * x]) [-3]
  , test "SX.pw_const" $ do
      t <- SX.sym "t"
      let e = Function.new "E" [t] [C.pwConst t (SX.new [0, 2, 3 :: Double]) (SX.new [7, 1, 3, 5 :: Double]) :: SX]
      forM_ [(-2, 7), (-1, 7), (0, 1), (1, 1), (1.9999, 1), (2, 3), (2.5, 3), (3, 5), (10, 5)] $ \(v, r) ->
        checkArray (C.apply1 e [DM.new v]) (DM.new (r :: Double))
  , test "SX.pw_lin" $ do
      t <- SX.sym "t"
      let e = Function.new "E" [t] [C.pwLin t (SX.new [0, 2, 3, 5 :: Double]) (SX.new [7, 1, 3, 2 :: Double]) :: SX]
      forM_ [(-2, 13), (-1, 10), (0, 7), (1, 4), (2, 1), (2.5, 2), (3, 3), (4, 2.5), (5, 2), (7, 1)] $ \(v, r) ->
        checkArray (C.apply1 e [DM.new v]) (DM.new (r :: Double))
  , test "SX.quadratic" $ do
      x <- SX.sym "x"
      assertBool "sin" (not (C.isQuadratic (sin x) x))
      assertBool "x^3" (not (C.isQuadratic (x ** 3) x))
      assertBool "x^2" (C.isQuadratic (x ** 2) x)
      assertBool "4x" (C.isQuadratic (4 * x) x)
      assertBool "5" (C.isQuadratic (5 :: SX) x)
  , test "SX.evalf" $ do
      x <- SX.sym "x"
      checkArray (C.evalf (5 :: SX)) 5
      assertThrows "since variables [x] are free" (return $! C.evalf x)
  ]
