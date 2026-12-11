-- Numeric classes for the matrix types: elementwise, as casadi's operators; mtimes is the matrix product

instance Num DM where
  (+) = g'plus
  (-) = g'minus
  (*) = g'times
  negate = m'DM'uminus
  abs = g'abs
  signum = g'sign
  fromInteger n = m'DM'new (fromInteger n :: Double)

instance Fractional DM where
  (/) = g'rdivide
  fromRational r = m'DM'new (fromRational r :: Double)

instance Floating DM where
  pi = m'DM'new (pi :: Double)
  exp = g'exp
  log = g'log
  sqrt = g'sqrt
  (**) = g'power
  sin = g'sin
  cos = g'cos
  tan = g'tan
  asin = g'asin
  acos = g'acos
  atan = g'atan
  sinh = g'sinh
  cosh = g'cosh
  tanh = g'tanh
  asinh = g'asinh
  acosh = g'acosh
  atanh = g'atanh
  log1p = g'log1p
  expm1 = g'expm1

instance Show DM where
  show = m'DM'str

instance Num SX where
  (+) = g'plus
  (-) = g'minus
  (*) = g'times
  negate = m'SX'uminus
  abs = g'abs
  signum = g'sign
  fromInteger n = m'SX'new (fromInteger n :: Double)

instance Fractional SX where
  (/) = g'rdivide
  fromRational r = m'SX'new (fromRational r :: Double)

instance Floating SX where
  pi = m'SX'new (pi :: Double)
  exp = g'exp
  log = g'log
  sqrt = g'sqrt
  (**) = g'power
  sin = g'sin
  cos = g'cos
  tan = g'tan
  asin = g'asin
  acos = g'acos
  atan = g'atan
  sinh = g'sinh
  cosh = g'cosh
  tanh = g'tanh
  asinh = g'asinh
  acosh = g'acosh
  atanh = g'atanh
  log1p = g'log1p
  expm1 = g'expm1

instance Show SX where
  show = m'SX'str

instance Num MX where
  (+) = g'plus
  (-) = g'minus
  (*) = g'times
  negate = m'MX'uminus
  abs = g'abs
  signum = g'sign
  fromInteger n = m'MX'new (fromInteger n :: Double)

instance Fractional MX where
  (/) = g'rdivide
  fromRational r = m'MX'new (fromRational r :: Double)

instance Floating MX where
  pi = m'MX'new (pi :: Double)
  exp = g'exp
  log = g'log
  sqrt = g'sqrt
  (**) = g'power
  sin = g'sin
  cos = g'cos
  tan = g'tan
  asin = g'asin
  acos = g'acos
  atan = g'atan
  sinh = g'sinh
  cosh = g'cosh
  tanh = g'tanh
  asinh = g'asinh
  acosh = g'acosh
  atanh = g'atanh
  log1p = g'log1p
  expm1 = g'expm1

instance Show MX where
  show = m'SharedObject'str

instance Show Sparsity where
  show = m'SharedObject'str

instance Show Function where
  show = m'SharedObject'str

-- | A matrix index: an integer (negative counts from the end), a slice or a list of integers.
-- Integer literals are indices: x ! 0, x !. (1, all_)
data Index = IInt !Int | ISlice !Int !Int !Int | IList [Int]

instance Num Index where
  fromInteger = IInt . fromInteger
  (+) = intIndexOp (+)
  (-) = intIndexOp (-)
  (*) = intIndexOp (*)
  negate = intIndexOp (-) (IInt 0)
  abs = intIndexOp (\_ b -> abs b) (IInt 0)
  signum = intIndexOp (\_ b -> signum b) (IInt 0)

-- Arithmetic on integer indices only
intIndexOp :: (Int -> Int -> Int) -> Index -> Index -> Index
intIndexOp f (IInt a) (IInt b) = IInt (f a b)
intIndexOp _ _ _ = error "Index: arithmetic needs integer indices"

instance Enum Index where
  toEnum = IInt
  fromEnum (IInt i) = i
  fromEnum _ = error "Index: only an integer index is enumerable"

instance ToRV Index where
  withRV i k = case i of
    IInt n -> withRV n k
    IList l -> withRV l k
    ISlice a b s -> withRV (m'Slice'newWith a b s) k
  -- A list index takes the IM overloads, the others the Slice ones: C++ decides
  rvDynamic (IList _) = True
  rvDynamic _ = False

-- An index takes the Slice overloads; C++ dispatches lists to the IM ones
type instance Kind Index = Slice

-- | The whole range, Python's :
indexAll :: Index
indexAll = ISlice 0 maxIndex 1

maxIndex :: Int
maxIndex = maxBound

-- | Indexing, mutation and evaluation of the matrix types
class Copyable m => MatrixSupport m where
  -- | Entries by linear index
  getAt :: m -> Index -> m
  -- | Entries by row and column
  getAt2 :: m -> Index -> Index -> m
  -- | Nonzeros by index
  getNzAt :: m -> Index -> m
  -- | Changes of a private copy (see modify)
  writeAt :: Mutable s m -> Index -> m -> ST s ()
  writeAt2 :: Mutable s m -> Index -> Index -> m -> ST s ()
  writeNz :: Mutable s m -> Index -> m -> ST s ()
  -- | Evaluation: numeric for DM (a failure throws), symbolic otherwise
  callFn :: Function -> [m] -> [m]
  -- | A constant of this type
  fromDM :: DM -> m

instance MatrixSupport DM where
  getAt x i = m'DM'get x i
  getAt2 x i j = m'DM'getWith x i j
  getNzAt x i = m'DM'getNz x i
  writeAt mx i v = m'DM'set mx v i
  writeAt2 mx i j v = m'DM'setWith mx v i j
  writeNz mx i v = m'DM'setNz mx v i
  callFn f xs = either throw id (m'Function'call f xs)
  fromDM = id

instance MatrixSupport SX where
  getAt x i = m'SX'get x i
  getAt2 x i j = m'SX'getWith x i j
  getNzAt x i = m'SX'getNz x i
  writeAt mx i v = m'SX'set mx v i
  writeAt2 mx i j v = m'SX'setWith mx v i j
  writeNz mx i v = m'SX'setNz mx v i
  callFn f xs = m'Function'callSymbolic f xs
  fromDM x = pureCall e'new_SX [arg x] 1 out1

instance MatrixSupport MX where
  getAt x i = m'MX'get x i
  getAt2 x i j = m'MX'getWith x i j
  getNzAt x i = m'MX'getNz x i
  writeAt mx i v = m'MX'set mx v i
  writeAt2 mx i j v = m'MX'setWith mx v i j
  writeNz mx i v = m'MX'setNz mx v i
  callFn f xs = m'Function'callSymbolic f xs
  fromDM x = pureCall e'new_MX [arg x] 1 out1

-- | The outputs of f for the inputs xs
apply :: (IsFunction f, MatrixSupport m) => f -> [m] -> [m]
apply f = callFn (asFunction f)
instance LitDefault n Index
