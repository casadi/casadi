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
--

import qualified Casadi as C
import qualified Casadi.SX as SX
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi (DM, SX)
import Control.Monad (unless, when)
import Data.Bits (shiftR, xor)
import Data.Word (Word64)
import System.Environment (lookupEnv)
import System.Exit (exitSuccess)

-- numpy's default_rng(0) is not reproduced: a small seeded generator (SplitMix64) gives standard normals instead
random :: Word64 -> (Double, Word64)
random s = (fromIntegral (z3 `shiftR` 11) / 2 ^ (53 :: Int), s')
  where
    s' = s + 0x9E3779B97F4A7C15
    z1 = (s' `xor` (s' `shiftR` 30)) * 0xBF58476D1CE4E5B9
    z2 = (z1 `xor` (z1 `shiftR` 27)) * 0x94D049BB133111EB
    z3 = z2 `xor` (z2 `shiftR` 31)

-- Box-Muller
standardNormal :: Word64 -> (Double, Word64)
standardNormal s = (sqrt (-2 * log (1 - u1)) * cos (2 * pi * u2), s2)
  where
    (u1, s1) = random s
    (u2, s2) = random s1

-- An nrow-by-ncol matrix of draws, row by row
matrix :: Int -> Int -> (Word64 -> (Double, Word64)) -> Word64 -> (DM, Word64)
matrix nrow ncol gen s0 = (DM.new [take ncol (drop (r * ncol) vals) | r <- [0 .. nrow - 1]], s1)
  where
    (vals, s1) = draw (nrow * ncol) s0
    draw 0 s = ([], s)
    draw k s = let (v, s') = gen s; (rest, s'') = draw (k - 1) s' in (v : rest, s'')

allclose :: [Double] -> [Double] -> Double -> Double -> Bool
allclose a b rtol atol = length a == length b && and (zipWith (\x y -> abs (x - y) <= atol + rtol * abs y) a b)

main :: IO ()
main = do
  skip <- lookupEnv "SKIP_DAQP_TESTS"
  when (skip /= Nothing || not (C.hasConic "daqp")) exitSuccess

  let n = 100
      m = 80
      ms = 55

  x <- SX.symVec"x" n

  -- --- Hessian: dense symmetric matrix ---
  let (mm, s1) = matrix n n standardNormal 0
      h = 0.5 * C.mtimes mm (DM.t mm) :: DM -- symmetrize

  -- --- Linear term ---
  let (f0, s2) = matrix n 1 standardNormal s1
      f = 100 * f0

  -- --- Constraint matrix and bounds ---
  let (a, s3) = matrix m n standardNormal s2
      (bu, s4) = matrix m 1 random s3
      (bl, _) = matrix m 1 random s4
      bupper = 20 * bu
      blower = -20 * bl

  let discrete = [i < ms | i <- [0 .. n - 1]]
      lbx = [if i < ms then 0 else -10 | i <- [0 .. n - 1]] :: [Double]
      ubx = [if i < ms then 1 else 10 | i <- [0 .. n - 1]] :: [Double]

  let qp = Map.fromList
        [ ("f", 0.5 * C.mtimesList [SX.t x, SX.new h, x] + C.mtimes (SX.new (DM.t f)) x)
        , ("x", x)
        , ("g", C.mtimes (SX.new a) x)
        ] :: Map.Map String SX
      args = Map.fromList [("lbx", DM.new lbx), ("ubx", DM.new ubx), ("lbg", blower), ("ubg", bupper)]

  -- Using casadi qpsol
  let solver = C.qpsolWith "solver" "daqp" qp (Map.fromList [("discrete", C.toValue discrete)])
  daqpSol <- C.orThrow (Function.call solver args)
  putStrLn ("Optimal solution: " ++ show (DM.nonzeros (daqpSol Map.! "x")))
  putStrLn ("Optimal objective: " ++ show (DM.toDouble (daqpSol Map.! "f")))

  -- Using casadi conic
  -- let solver = C.conicWith "solver" "daqp"
  --       (Map.fromList [("h", DM.sparsity h), ("a", DM.sparsity a)])
  --       (Map.fromList [("discrete", C.toValue discrete)])

  stats <- Function.stats solver
  putStrLn ("DAQP BnB infos: solver.stats()['bnb_itercount']=" ++ show (stats Map.! "bnb_itercount")
            ++ ", solver.stats()['bnb_nodecount']=" ++ show (stats Map.! "bnb_nodecount"))

  -- The remainder cross-checks DAQP against gurobi; skip it alone so that the DAQP
  -- part above still runs when gurobi is unavailable.
  skipG <- lookupEnv "SKIP_GUROBI_TESTS"
  when (skipG /= Nothing || not (C.hasConic "gurobi")) exitSuccess
  let gsolver = C.qpsolWith "solver" "gurobi" qp (Map.fromList [("discrete", C.toValue discrete)])
  guSol <- C.orThrow (Function.call gsolver args)
  putStrLn ("Optimal solution: " ++ show (DM.nonzeros (guSol Map.! "x")))
  putStrLn ("Optimal objective: " ++ show (DM.toDouble (guSol Map.! "f")))
  unless (allclose (DM.nonzeros (daqpSol Map.! "x")) (DM.nonzeros (guSol Map.! "x")) 1e-6 1e-6) $ fail "solutions are different"
  unless (allclose [DM.toDouble (guSol Map.! "f")] [DM.toDouble (daqpSol Map.! "f")] 1e-6 1e-6) $ fail "optimal objectives are different"
