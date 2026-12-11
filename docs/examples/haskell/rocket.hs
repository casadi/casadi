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
import Casadi ((!), DM, MX)

main :: IO ()
main = do
  -- Control
  u <- MX.sym "u"

  -- State
  x <- MX.symVec"x" 3
  let v = x ! 1 -- speed
      m = x ! 2 -- mass
  -- (x ! 0 is the position)

  -- ODE right hand side
  let sdot = v
      vdot = (u - 0.05 * v * v) / m
      mdot = -0.1 * u * u
      xdot = C.vcat [sdot, vdot, mdot]

  -- ODE right hand side function
  let f = Function.new "f" [x, u] [xdot]

  -- Integrate with Explicit Euler over 0.2 seconds
  let dt = 0.01 -- Time step
      euler xj _ = let [fj] = C.apply f [xj, u] in xj + dt * fj
      xj = foldl euler x [1 .. 20 :: Int]

  -- Discrete time dynamics function
  let ff = Function.new "F" [x, u] [xj]

  -- Number of control segments
  let nu = 50

  -- Control for all segments
  uu <- MX.symVec"U" nu

  -- Initial conditions
  let x0 = MX.new [0, 0, 1 :: Double]

  -- Integrate over all intervals
  let step xx k = head (C.apply ff [xx, uu ! fromIntegral k])
      xx = foldl step x0 [0 .. nu - 1]

  -- Objective function and constraints
  let j = C.mtimes (MX.t uu) uu -- u'*u in Matlab
      g = xx ! C.range 0 2 -- x(1:2) in Matlab

  -- NLP
  let nlp = Map.fromList [("x", uu), ("f", j), ("g", g)]

  -- Allocate an NLP solver
  let opts = Map.fromList [("ipopt.tol", C.toValue (1e-10 :: Double)), ("expand", C.toValue True)]
      solver = C.nlpsolWith "solver" "ipopt" nlp opts

  -- Bounds on u and initial condition, bounds on g
  let arg = Map.fromList [("lbx", -0.5), ("ubx", 0.5), ("x0", 0.4), ("lbg", DM.new [10, 0 :: Double]), ("ubg", DM.new [10, 0 :: Double])]

  -- Solve the problem
  res <- C.orThrow (Function.call solver (arg :: Map.Map String DM))

  -- Get the solution (Python plots x and lam_x)
  putStrLn ("f: " ++ show (res Map.! "f"))
  putStrLn ("x: " ++ show (res Map.! "x"))
  putStrLn ("lam_x: " ++ show (res Map.! "lam_x"))
