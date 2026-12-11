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
import qualified Casadi as C
import qualified Casadi.MX as MX
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi (DM)

main :: IO ()
main = do
  -- Consider the following nonlinear system with two states and one control input:
  x1 <- MX.sym "x1"
  x2 <- MX.sym "x2"
  u <- MX.sym "u"
  let x = C.vcat [x1, x2]
      xdot = C.vcat [(1 - x2 ** 2) * x1 - x2 + u, x1]

  -- In addition to the dynamics, we are also interested in the sum-of-squares distance from the origin:
  let y = x1 ** 2 + x2 ** 2

  -- We want to simulate this system over T seconds, with the control discretized into N intervals:
  -- Time horizon, discretization
  let n = 10
      tEnd = 10
      tgrid = DM.nonzeros (C.linspace (0 :: DM) (DM.new tEnd) (n + 1) :: DM)

  -- We will integrate the problem using CVODES, while also calculating the integral of y
  let dae = Map.fromList [("x", x), ("u", u), ("ode", xdot), ("quad", y)]
      f = C.integratorGrid "F" "cvodes" dae (head tgrid) (tail tgrid)

  -- We are also interested in the pointwise values of y, so let's create a function for that too
  let yfun = Function.named "yfun" [x] [y] ["x"] ["y"]

  -- Let's define initial conditions for x and values for the piecewise constant controls
  let uVal = DM.nonzeros (C.linspace (-1 :: DM) (1 :: DM) n :: DM)
      x0 = [0, 0]

  -- We can simulate the system as follows:
  fk <- C.orThrow (Function.call f (Map.fromList [("x0", DM.new x0), ("u", DM.new uVal)]))

  -- Let's add the state at the initial time to xf and qf
  let xf = C.hcat [DM.new x0, fk Map.! "xf"] :: DM
      qf = C.hcat [0, fk Map.! "qf"] :: DM

  -- Call yfun to get y at each grid point
  let [yf] = C.apply yfun [xf]

  -- Print simulation trajectories and pointwise sum of squares contribution to y, which we compare with the integral of y
  let ySim = DM.nonzeros yf
  putStrLn ("tgrid: " ++ show tgrid)
  putStrLn ("u: " ++ show uVal)
  putStrLn ("x_sim: " ++ show xf)
  putStrLn ("y_sim: " ++ show yf)
  putStrLn ("q_sim: " ++ show qf)
  putStrLn ("T/N*cumsum(y_sim): " ++ show (tail (scanl (\s v -> s + tEnd / fromIntegral n * v) 0 ySim)))
