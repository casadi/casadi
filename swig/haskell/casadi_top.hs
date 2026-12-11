-- Elementwise comparisons of one matrix type, as symbolic expressions; chain bounds as 0 .<= (x .<= 1)
infix 4 .<=, .>=, .<, .>, .==, ./=

(.<=), (.>=), (.<), (.>), (.==), (./=) :: I.Matrix m => m -> m -> m
a .<= b = I.g'le a b
a .>= b = I.g'ge a b
a .< b = I.g'lt a b
a .> b = I.g'gt a b
a .== b = I.g'eq a b
a ./= b = I.g'ne a b

-- Indexing, 0-based: x ! k, x !. (i, j), nz x k; all_, range, from, upto, stride and list build indices
infixl 9 !, !.

x ! i = I.getAt x i
x !. (i, j) = I.getAt2 x i j
nz x k = I.getNzAt x k

all_ = I.indexAll
range a b = I.ISlice a b 1
from a = I.ISlice a I.maxIndex 1
upto b = I.ISlice 0 b 1
stride a b s = I.ISlice a b s
-- | Every s-th entry: Python's ::s; from a with step s: a::s
step s = I.ISlice 0 I.maxIndex s
fromStep a s = I.ISlice a I.maxIndex s
list = I.IList
-- | An Int as an index
ix :: P.Int -> I.Index
ix = I.IInt

-- | A matrix index
type Index = I.Index

-- Changes of a private copy: modify x (\mx -> writeAt2 mx 0 2 v)
writeAt = I.writeAt
writeAt2 = I.writeAt2
writeNz = I.writeNz

-- | The outputs of a function: numeric for DM, symbolic for SX and MX
apply = I.apply

-- | The first output of a function
apply1 :: (I.IsFunction f, I.Matrix m) => f -> [m] -> m
apply1 f xs = case I.apply f xs of
  (y : _) -> y
  [] -> P.error "apply1: the function has no outputs"

-- | Scaling by a number: 2 *^ x, x ^* 2
infixl 7 *^, ^*

(*^) :: I.Matrix m => P.Double -> m -> m
a *^ x = fromDouble a P.* x

(^*) :: I.Matrix m => m -> P.Double -> m
x ^* a = x P.* fromDouble a

-- | A constant as any matrix type: DM, SX or MX
fromDM :: I.Matrix m => I.DM -> m
fromDM = I.fromDM

fromDouble :: I.Matrix m => P.Double -> m
fromDouble x = I.fromDM (I.m'DM'new x)
