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
-- The Python original uses numpy only (no CasADi); this port uses plain Haskell arrays.

{-# LANGUAGE BangPatterns #-}

import Data.Array.Unboxed
import Data.List (foldl')

inf :: Double
inf = 1 / 0

-- System dynamics
f :: Double -> Double -> Double -> (Double, Double, Double)
f x1 x2 u = ((1 - x2 * x2) * x1 - x2 + u, x1, x1 * x1 + x2 * x2 + u * u)

linspace :: Double -> Double -> Int -> [Double]
linspace a b n = [a + (b - a) * fromIntegral i / fromIntegral (n - 1) | i <- [0 .. n - 1]]

main :: IO ()
main = do
  -- End time
  let tEnd = 10
  -- Number of control intervals
      n = 20
  -- Number of Runge-Kutta 4 steps per interval and step size
      nk = 20 :: Int
      dt = tEnd / fromIntegral (n * nk)
  -- Number of discrete control values
      nu = 101
  -- Number of discrete state values
      nx = 101

  -- Control enumeration
  let uGrid = listArray (0, nu - 1) (linspace (-1) 1 nu) :: UArray Int Double

  -- State space enumeration (meshgrid: element [i2*nx + i1] holds (x1[i1], x2[i2]))
  let x1s = listArray (0, nx - 1) (linspace (-1) 1 nx) :: UArray Int Double
      x2s = x1s
      idx i2 i1 = i2 * nx + i1
      ne = nx * nx

  -- For each control action and state, precalculate next state and stage cost
  let simulate u i2 i1 =
        let rk4 (!a, !b, !q) _ =
              let (k1a, k1b, k1q) = f a b u
                  (k2a, k2b, k2q) = f (a + dt / 2 * k1a) (b + dt / 2 * k1b) u
                  (k3a, k3b, k3q) = f (a + dt / 2 * k2a) (b + dt / 2 * k2b) u
                  (k4a, k4b, k4q) = f (a + dt * k3a) (b + dt * k3b) u
              in ( a + dt / 6 * (k1a + 2 * k2a + 2 * k3a + k4a)
                 -- NB: the Python original updates X1_k in place while k1_x2 aliases it,
                 -- so its x2 update uses the new x1 (minimal cost 2.817428...); this is plain RK4
                 , b + dt / 6 * (k1b + 2 * k2b + 2 * k3b + k4b)
                 , q + dt / 6 * (k1q + 2 * k2q + 2 * k3q + k4q) )
            (xe1, xe2, q0) = foldl' rk4 (x1s ! i1, x2s ! i2, 0) [1 .. nk]
            -- Find out which state comes next (index); round is round-half-even, as numpy's
            j1 = round ((xe1 + 1) / 2 * fromIntegral (nx - 1)) :: Int
            j2 = round ((xe2 + 1) / 2 * fromIntegral (nx - 1)) :: Int
            -- Infinite cost if state gets out-of-bounds
            out j = j < 0 || j >= nx
            q = if out j1 || out j2 then inf else q0
        in (q, if out j1 then 0 else j1, if out j2 then 0 else j2)
      table u =
        let rs = [simulate u i2 i1 | i2 <- [0 .. nx - 1], i1 <- [0 .. nx - 1]]
        in ( listArray (0, ne - 1) [q | (q, _, _) <- rs] :: UArray Int Double
           , listArray (0, ne - 1) [a | (_, a, _) <- rs] :: UArray Int Int
           , listArray (0, ne - 1) [b | (_, _, b) <- rs] :: UArray Int Int )
      tables = listArray (0, nu - 1) [table (uGrid ! k) | k <- [0 .. nu - 1]] :: Array Int (UArray Int Double, UArray Int Int, UArray Int Int)
      stageJ k = let (q, _, _) = tables ! k in q
      nextX1 k = let (_, a, _) = tables ! k in a
      nextX2 k = let (_, _, b) = tables ! k in b

  -- Calculate cost-to-go (no end cost) and optimal control
  let backward (j, tab) _ =
        -- Test all control actions: cost to go for the previous step, optimal control action
        let best e = foldl' (\(!bj, !bu) uind ->
                               let t = j ! idx (nextX2 uind ! e) (nextX1 uind ! e) + stageJ uind ! e
                               in if t < bj then (t, uind) else (bj, bu)) (inf, -1) [0 .. nu - 1]
            bs = map best [0 .. ne - 1]
        in (listArray (0, ne - 1) (map fst bs) :: UArray Int Double, (listArray (0, ne - 1) (map snd bs) :: UArray Int Int) : tab)
      (jFinal, uOptTab) = foldl' backward (listArray (0, ne - 1) (replicate ne 0), []) [1 .. n]
  -- uOptTab is ordered by stage, since the last stage was computed first

  -- Find optimal control starting at x1=0, x2=1
  let forward (i1, i2, cost, us, x1o, x2o) k =
        -- Get the optimal control and go to next step
        let uInd = (uOptTab !! k) ! idx i2 i1
            cost' = cost + stageJ uInd ! idx i2 i1
            i1' = nextX1 uInd ! idx i2 i1
            i2' = nextX2 uInd ! idx i2 i1
        in (i1', i2', cost', us ++ [uGrid ! uInd], x1o ++ [x1s ! i1'], x2o ++ [x2s ! i2'])
      i10 = nx `div` 2
      i20 = nx - 1
      (_, _, cost, uOpt, x1Opt, x2Opt) = foldl' forward (i10, i20, 0, [], [x1s ! i10], [x2s ! i20]) [0 .. n - 1]

  -- Optimal cost
  putStrLn ("Minimal cost:  " ++ show cost)
  if abs (cost - jFinal ! idx (nx - 1) (nx `div` 2)) < 1e-8 then pure () else fail "consistency check" -- Consistency check

  -- Print the trajectories
  putStrLn ("x1 trajectory: " ++ show x1Opt)
  putStrLn ("x2 trajectory: " ++ show x2Opt)
  putStrLn ("u trajectory: " ++ show uOpt)
