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
-- Car race along a track
-- ----------------------
-- An optimal control problem (OCP),
-- solved with direct multiple-shooting.
--
-- For more information see: http://labs.casadi.org/OCP

import Casadi ((!), (!.), (.==), (.<=), (.>=), all_)
import qualified Casadi as C
import qualified Casadi.MX as MX
import qualified Casadi.Opti as Opti
import qualified Casadi.OptiSol as OptiSol
import Control.Monad (forM_)

main :: IO ()
main = do
  let n = 100 -- number of control intervals

  opti <- Opti.new -- Optimization problem

  -- ---- decision variables ---------
  x <- Opti.variableWith opti 2 (n + 1) "full" -- state trajectory
  let pos = x !. (0, all_)
      speed = x !. (1, all_)
  u <- Opti.variableWith opti 1 n "full" -- control trajectory (throttle)
  t <- Opti.variable opti -- final time

  -- ---- objective          ---------
  Opti.minimize opti t -- race in minimal time

  -- ---- dynamic constraints --------
  let f xs us = C.vcat [xs ! 1, us - xs ! 1] :: MX.MX -- dx/dt = f(x,u)

  let dt = t / fromIntegral n -- length of a control interval
  forM_ [0 .. n - 1] $ \k -> do
    -- Runge-Kutta 4 integration
    let xk = x !. (all_, fromIntegral k)
        uk = u !. (all_, fromIntegral k)
        k1 = f xk uk
        k2 = f (xk + dt / 2 * k1) uk
        k3 = f (xk + dt / 2 * k2) uk
        k4 = f (xk + dt * k3) uk
        xNext = xk + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    Opti.subjectTo opti (x !. (all_, fromIntegral k + 1) .== xNext) -- close the gaps

  -- ---- path constraints -----------
  let limit p = 1 - sin (2 * pi * p) / 2
  Opti.subjectTo opti (speed .<= limit pos) -- track speed limit
  Opti.subjectTo opti (0 .<= (u .<= 1)) -- control is limited

  -- ---- boundary conditions --------
  Opti.subjectTo opti (pos ! 0 .== 0) -- start at position 0 ...
  Opti.subjectTo opti (speed ! 0 .== 0) -- ... from stand-still
  Opti.subjectTo opti (pos ! (-1) .== 1) -- finish line at position 1

  -- ---- misc. constraints  ----------
  Opti.subjectTo opti (t .>= 0) -- Time must be positive

  -- ---- initial values for solver ---
  Opti.setInitial opti speed 1
  Opti.setInitial opti t 1

  -- ---- solve NLP              ------
  Opti.solver opti "ipopt" -- set numerical backend
  sol <- Opti.solve opti -- actual solve

  -- ---- post-processing        ------
  tv <- OptiSol.value sol t
  sv <- OptiSol.value sol speed
  putStrLn ("minimal lap time: " ++ show tv)
  putStrLn ("speed: " ++ show sv)
