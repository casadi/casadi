--
--     MIT No Attribution
--
--     Copyright (C) 2010-2023 Joel Andersson, Joris Gillis, Moritz Diehl, KU Leuven.
--
--     Permission is hereby granted, free of charge, to any person obtaining a copy of this
--     software and associated documentation files (the "Software"), to deal in the Software
--     without restriction, including without limitation the rights to use, copy, modify,
--     merge, publish, distribute, sublicense, and/or sell copies of the Software, and to
--     permit persons to whom the Software is furnished to do so.
--
--     THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED,
--     INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A
--     PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
--     HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
--     OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
--     SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
--
-- Legendre-Gauss-Lobatto transcription of an optimal-control problem.

import qualified Casadi as C
import qualified Casadi.MX as MX
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Casadi.Opti as Opti
import qualified Casadi.OptiSol as OptiSol
import qualified Casadi.Sparsity as Sparsity
import Casadi (DM, MX, (!.), (.==), (*^), all_)
import Control.Monad (forM_)
import Text.Printf (printf)

-- | Legendre polynomial P_N(x), its derivative P'_N(x) and P''_N(x), by numerically
-- stable three-term recurrence relations
legendreAll :: Int -> Double -> (Double, Double, Double)
legendreAll 0 _ = (1, 0, 0)
legendreAll n x = go 1 (1, x) (0, 1) (0, 0)
  where
    go k (p0, p1) (dp0, dp1) (d2p0, d2p1)
      | k >= n = (p1, dp1, d2p1)
      | otherwise =
          let kf = fromIntegral k
              p2 = ((2 * kf + 1) * x * p1 - kf * p0) / (kf + 1)
              dp2 = ((2 * kf + 1) * (p1 + x * dp1) - kf * dp0) / (kf + 1)
              d2p2 = ((2 * kf + 1) * (2 * dp1 + x * d2p1) - kf * d2p0) / (kf + 1)
          in go (k + 1) (p1, p2) (dp1, dp2) (d2p1, d2p2)

-- | Given N intervals, the N+1 Legendre-Gauss-Lobatto (LGL) points on [-1, 1]:
-- the roots of (1-x**2)P'_N(x)
lglNodes :: Int -> [Double]
lglNodes n
  | n < 1 = error "Degree N must be at least 1."
  | otherwise = [0.5 * (x !! i - x !! (n - i)) | i <- [0 .. n]] -- use symmetry to remove round-off errors
  where
    -- inital guess, then Newton iterations on the interior points
    guess = [-cos (pi * fromIntegral k / fromIntegral n) | k <- [0 .. n]]
    newton :: Int -> [Double] -> [Double]
    newton it xs
      | it >= 100 = xs
      | otherwise =
          let dx = [dp / d2p | xi <- xs, let (_, dp, d2p) = legendreAll n xi]
              xs' = zipWith (-) xs dx
          in if maximum (0 : map abs dx) < 1e-15 then xs' else newton (it + 1) xs'
    interior = if n > 1 then newton 0 (take (n - 1) (drop 1 guess)) else []
    x = [-1] ++ interior ++ [1]

-- | LGL quadrature weights for N+1 nodes on [-1, 1]: wi=2/[(N)(N+1)(P_N(x_i))**2]
lglWeights :: Int -> [Double]
lglWeights n = [0.5 * (w !! i + w !! (n - i)) | i <- [0 .. n]] -- symmetry to avoid round-off errors
  where
    w = [2 / (fromIntegral (n * (n + 1)) * p * p) | xi <- lglNodes n, let (p, _, _) = legendreAll n xi]

-- | The (N+1)x(N+1) LGL differentiation matrix, by exact polynomial ratios and the negative-sum trick:
-- Yd=DY gives the derivative at the LGL points of the Lagrange polynomial through Y
lglDiffMatrix :: Int -> [[Double]]
lglDiffMatrix n = [[0.5 * (d !! i !! j - d !! (n - i) !! (n - j)) | j <- [0 .. n]] | i <- [0 .. n]]
  where
    x = lglNodes n
    p = [pn | xi <- x, let (pn, _, _) = legendreAll n xi]
    off i j = if i == j then 0 else p !! i / p !! j / (x !! i - x !! j)
    d = [[if i == j then -sum [off i k | k <- [0 .. n]] else off i j | j <- [0 .. n]] | i <- [0 .. n]]

-- | LGL nodes, quadrature weights and differentiation matrix
lglSetup :: Int -> ([Double], [Double], DM)
lglSetup n = (lglNodes n, lglWeights n, DM.new (lglDiffMatrix n))

data Solution = Solution
  { varAnalytical :: [[Double]]
  , varNumerical :: [[Double]]
  , ts :: [Double]
  , hamiltonian :: DM
  , constraintJacobianSparsity :: Sparsity.Sparsity
  , stateVariableCount :: Int
  , defectConstraintCount :: Int
  }

-- | Solves the OCP with N LGL intervals (degree of the state polynomial); c scales a denser analytical grid
solveOcp :: Int -> Int -> IO Solution
solveOcp n c = do
  -- OCP definition
  -- Example 1 of "A Pseudospectral Method for the Optimal Control of
  -- Constrained Feedback Linearizable Systems"
  -- Qi Gong , Wei Kang, and I. Michael Ross
  -- number of states, controls, dynamics, lagrange term, intial state
  -- initial and final time
  let nx = 2
      nu = 1
  x <- MX.symVec"x" nx
  u <- MX.symVec"u" nu
  let xd = Function.new "xd" [x, u] [C.vcat [(x !. (1, 0)) ** 3, u]]
      lag = Function.new "lag" [x, u] [4 * u ** 2]
      xT0 = DM.new [0, 1 :: Double]
      t0 = 0 :: Double
      tf = 2 :: Double

  -- decision variables
  -- N+1 LGL points [-1,1] tau mapped to physical [t0,tf]
  -- t=0.5(tf-t0)tau+0.5(tf+t0)
  -- state and control at these points decision variables
  nlp <- Opti.new
  xx <- Opti.variableWith nlp nx (n + 1) "full"
  uu <- Opti.variableWith nlp nu (n + 1) "full"
  let x0 = xx !. (all_, 0)
      xf = xx !. (all_, -1)

  -- obtain LGL nodes, quadrature weights, differentiation matrices
  let (tau, wi, d) = lglSetup n
      wiRow = MX.new (DM.new [wi])

  -- define event, defect constraints
  let event = x0 - MX.new xT0
      -- differentiation matrix
      xdMap = C.apply1 (Function.map xd (n + 1)) [xx, uu]
      defect = C.mtimes xx (MX.new (DM.t d)) - ((tf - t0) / 2) *^ xdMap .== 0 -- to extract dual vars later

  -- intergral approx. with quadrature
  let mayer = 4 * xf !. (0, 0) + xf !. (1, 0)
      lagMap = C.apply1 (Function.map lag (n + 1)) [xx, uu]
      lagrange = (0.5 * (tf - t0)) *^ C.dot wiRow lagMap
      objective = lagrange + mayer :: MX

  Opti.minimize nlp objective
  Opti.subjectTo nlp defect
  Opti.subjectTo nlp (event .== 0)

  -- ipopt solver and initial guess from linear interpolation
  Opti.solver nlp "ipopt"
  let lin = C.linspace (0 :: DM) (1 :: DM) (n + 1) :: DM
  Opti.setInitial nlp xx (C.vcat [DM.t lin, DM.t lin])
  Opti.setInitial nlp uu (uncurry DM.onesWith (MX.size uu))
  sol <- Opti.solve nlp

  -- numerical state control state derivative time costates
  xs <- OptiSol.value sol xx
  us <- (\v -> C.reshape v nu (-1)) <$> OptiSol.value sol uu
  xds <- OptiSol.value sol ((2 / (tf - t0)) *^ C.mtimes xx (MX.new (DM.t d)) :: MX)
  let tsv = [(tf - t0) / 2 * t + 0.5 * (tf + t0) | t <- tau]

  -- covector mapping principle (-Lagrange multipliers / quadrature weights)
  dualDefect <- Opti.dual nlp defect
  adjoint <- negate <$> OptiSol.value sol (dualDefect / C.repmatWith wiRow nx 1 :: MX)

  -- hamiltonian for the OCP
  let lagNum = C.apply1 (Function.map lag (n + 1)) [xs, us]
      ham = lagNum + C.sum1 (adjoint * xds)

  -- Analytical reference for the local solution computed here.
  let x1a t = -64 / (5 * (2 + t) ** 5) + 2 / 5
      x2a t = 4 / (2 + t) ** 2
      ua t = -8 / (2 + t) ** 3
      lam1a _ = 4
      lam2a t = 64 / (2 + t) ** 3
      td = [(tf - t0) / 2 * t + 0.5 * (tf + t0) | t <- lglNodes (n * c)]
      at m i k = DM.toDouble (m !. (i, fromIntegral k))
  g <- Opti.g nlp
  xv <- Opti.x nlp
  pure Solution
    { varAnalytical = [[x1a t, x2a t, ua t, lam1a t, lam2a t] | t <- td]
    , varNumerical = [[at xs 0 k, at xs 1 k, at us 0 k, at adjoint 0 k, at adjoint 1 k] | k <- [0 .. n]]
    , ts = tsv
    , hamiltonian = ham
    , constraintJacobianSparsity = MX.sparsity (C.jacobian g xv :: MX)
    , stateVariableCount = MX.numel xx
    , defectConstraintCount = MX.numel defect
    }

-- | primal dual solution vs analytical
printSolutionVerify :: Solution -> IO ()
printSolutionVerify s = do
  printf "%8s %12s %12s %12s %12s %12s\n" "t" "x_1" "x_2" "u" "lambda_1" "lambda_2"
  forM_ (zip (ts s) (varNumerical s)) $ \(t, v) ->
    printf "%8.4f %12.6f %12.6f %12.6f %12.6f %12.6f\n" t (v !! 0) (v !! 1) (v !! 2) (v !! 3) (v !! 4)
  -- Hamiltonian consistency check (a necessary optimality condition)
  -- constant for time-invariant problem
  -- zero for this specific problem
  putStrLn ("Hamiltonian: " ++ show (hamiltonian s))

-- | The dense state coupling from global polynomial differentiation
printJacobianSparsity :: Solution -> IO ()
printJacobianSparsity s = do
  let sp = constraintJacobianSparsity s
  -- Opti stacks X before U and the dynamics before the initial conditions.
  printf "Constraint Jacobian sparsity: %dx%d, nnz %d (states: %d, dynamics constraints: %d)\n"
    (Sparsity.size1 sp) (Sparsity.size2 sp) (Sparsity.nnz sp) (stateVariableCount s) (defectConstraintCount s)

-- | Solves the OCP for increasing grid sizes; a sudden dip in error with small grid sizes indicates
-- spectral convergence
spectralConvergence :: IO ()
spectralConvergence = forM_ [5, 10 .. 45] $ \i -> do
  s <- solveOcp i 1
  let err = foldl (zipWith max) (replicate 5 0) [zipWith (\a b -> abs (a - b)) a b | (a, b) <- zip (varAnalytical s) (varNumerical s)]
  printf "N = %2d: max. absolute error %s\n" i (show err)

main :: IO ()
main = do
  s <- solveOcp 25 3
  printSolutionVerify s
  printJacobianSparsity s
  spectralConvergence
