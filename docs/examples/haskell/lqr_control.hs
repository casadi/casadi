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
-- BLOCKED: qr (multiple outputs whose types depend on the argument type) has no Haskell mapping;
-- the rank of R is checked with det(R R') instead of the diagonal of the QR factor.
--
-- This example how an Linear Quadratic Regulator (LQR) can be designed
-- and simulated for a linear-time-invariant (LTI) system
--
-- Only the live part of the Python original is ported: everything after the
-- open-loop setup is commented out there (it uses the removed ControlSimulator).

import qualified Casadi as C
import qualified Casadi.DM as DM
import qualified Casadi.SX as SX
import Casadi (DM, SX)
import Control.Monad (unless)

main :: IO ()
main = do
  -- Problem statement
  -- -----------------------------------
  -- System dimensions
  let ns = 3 -- number of states
      nu = 2 -- number of controls
      n = 21 -- number of control intervals
      te = 10 :: Double -- end time [s]

  -- The system equations:   x' = A.x + B.u
  let a = DM.new [[0.4, 0.1, -2], [0, -0.3, 4], [1, 0, 0 :: Double]]
      b = DM.new [[1, 1], [0, 1], [1, 0 :: Double]]

  -- Inspect the open-loop system
  -- (numpy's linalg.eig: casadi has no numeric non-symmetric eigensolver, so
  --  take the roots of the characteristic polynomial det(A - l*I))
  l <- SX.sym "l"
  let charpoly = C.det (SX.new a - l * SX.eye ns) :: SX
      coeff = DM.nonzeros (C.evalf (C.polyCoeff charpoly l :: SX))
  putStrLn ("Open-loop eigenvalues:  " ++ show (cubicRoots coeff))
  let _tn = C.linspace (0 :: DM) (DM.new te) n :: DM

  -- Check if the system is controllable
  -- -----------------------------------
  let r = C.hcat (take ns (iterate (C.mtimes a) b)) :: DM

  -- R must be of full rank
  -- (no numeric SVD in casadi: R R' is nonsingular)
  let gram = DM.toDouble (C.det (C.mtimes r (DM.t r)) :: DM)
  unless (abs gram > 1e-9) $ fail "R is not of full rank"

  -- Simulation of the open-loop system
  -- -----------------------------------
  _y <- SX.symVec"y" ns
  _u <- SX.symVec"u" nu
  let _x0 = DM.new [1, 0, 0 :: Double]

  -- no control
  let u_ = C.repmatWith (DM.new [[-1, 1], [1, -1 :: Double]]) 1 ((n - 1) `div` 2) :: DM
  print u_

  _p <- SX.sym "p"
  pure ()

-- Roots of c0 x^3 + c1 x^2 + c2 x + c3, as (re, im) pairs
cubicRoots :: [Double] -> [(Double, Double)]
cubicRoots [c0, c1, c2, c3] = roots ++ [(x, 0)]
  where
    (a, b, cc) = (c1 / c0, c2 / c0, c3 / c0)
    -- One real root by Newton's method
    x = iterate (\y -> y - (((y + a) * y + b) * y + cc) / ((3 * y + 2 * a) * y + b)) 0 !! 100
    -- Deflate to x^2 + p x + q
    (p, q) = (a + x, b + (a + x) * x)
    disc = p * p / 4 - q
    roots
      | disc >= 0 = [(-p / 2 + sqrt disc, 0), (-p / 2 - sqrt disc, 0)]
      | otherwise = [(-p / 2, sqrt (-disc)), (-p / 2, -sqrt (-disc))]
cubicRoots _ = error "cubicRoots: four coefficients expected"
