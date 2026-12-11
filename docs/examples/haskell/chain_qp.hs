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
-- We want to model a chain attached to two supports and hanging in between. Let us discretise
-- it with N mass points connected by N-1 springs. Each mass i has position (yi,zi), i=1,...,N.
-- The equilibrium point of the system minimises the potential energy.
--
-- The potential energy of each spring is
-- Vi=D_i/2 * ((y_i-y_{i+1})^2 + (z_i-z_{i+1})^2)
--
-- The gravitational potential energy of each mass is
-- Vg_i = m_i*g0*z_i
--
-- The total potential energy is thus given by:
--
-- Vchain(y,z) = 1/2*sum{i=1,...,N-1} D_i ((y_i-y_{i+1})^2+(z_i-z_{i+1})^2) + g0 * sum{i=1,...,N} m_i * z_i
--
-- where y=[y_1,...,y_N] and z=[z_1,...,z_N]
--
-- We wish to solve
-- minimize{y,z} Vchain(y, z)
--
-- Subject to the piecewise linear ground constraints:
-- z_i >= zin
-- z_i - 0.1*y_i >= 0.5

import qualified Casadi as C
import qualified Casadi.SX as SX
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi (DM, SX, (!), stride)
import Control.Monad (forM)

inf :: Double
inf = 1 / 0

main :: IO ()
main = do
  -- Constants
  let n = 40 :: Int
      mI = 40 / fromIntegral n
      dI = 70 * fromIntegral n
      g0 = 9.81
      -- zmin = -inf -- unbounded
      zmin = 0.5 -- ground

  -- Create variables for the (y_i, z_i) coordinates
  yz <- forM [1 .. n] $ \i -> (,) <$> SX.sym ("y_" ++ show i) <*> SX.sym ("z_" ++ show i)
  let (ys, zs) = unzip yz

  -- Variables and their bounds
  let x = concat [[y, z] | (y, z) <- yz]
      bounds i
        | i == 1 = ([-2, 1], [-2, 1])
        | i == n = ([2, 1], [2, 1])
        | otherwise = ([-inf, zmin], [inf, inf])
      lbx = concatMap (fst . bounds) [1 .. n]
      ubx = concatMap (snd . bounds) [1 .. n]

  -- Spring potential, graviational potential
  let vchain = sum [SX.new (dI / 2) * ((yp - y) ** 2 + (zp - z) ** 2) | ((yp, zp), (y, z)) <- zip yz (tail yz)]
             + sum [SX.new (g0 * mI) * z | z <- zs]

  -- Slanted ground constraints
  let g = [z - 0.1 * y | (y, z) <- yz]
      lbg = replicate n 0.5
      ubg = replicate n inf

  -- Formulate QP
  let qp = Map.fromList [("x", C.vcat x), ("f", vchain), ("g", C.vcat g)]

  -- Solve with qpOASES
  let solver = C.qpsolWith "solver" "qpoases" qp (Map.fromList [("sparse", C.toValue True)])
  -- let solver = C.qpsol "solver" "gurobi" qp
  -- let solver = C.nlpsol "solver" "ipopt" qp

  -- Get the optimal solution
  sol <- C.orThrow $ Function.call solver $ Map.fromList
    [("lbx", DM.new lbx), ("ubx", DM.new ubx), ("lbg", DM.new lbg), ("ubg", DM.new ubg)]
  let xOpt = sol Map.! "x" :: DM
      fOpt = sol Map.! "f"
  putStrLn ("f_opt =  " ++ show fOpt)

  -- Retrieve the result
  let y0 = xOpt ! stride 0 maxBound 2
      z0 = xOpt ! stride 1 maxBound 2

  -- Plot the result (plotting dropped: print the chain instead)
  putStrLn ("y = " ++ show y0)
  putStrLn ("z = " ++ show z0)
  let yl = C.linspace (-2 :: DM) (2 :: DM) 100 :: DM
      zl = 0.5 + 0.1 * yl
  putStrLn ("ground line z - 0.1y >= 0.5 from (" ++ show (yl ! 0) ++ ", " ++ show (zl ! 0) ++ ") to (" ++ show (yl ! (-1)) ++ ", " ++ show (zl ! (-1)) ++ ")")
  _ <- pure ys
  pure ()
