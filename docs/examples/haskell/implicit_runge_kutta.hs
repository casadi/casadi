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
-- Demonstration on how to construct a fixed-step implicit Runge-Kutta integrator
-- @author: Joel Andersson, KU Leuven 2013

import qualified Casadi as C
import qualified Casadi.SX as SX
import qualified Casadi.MX as MX
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi (DM, MX, SX, (!), range)
import Control.Monad (forM_)
import Text.Printf (printf)

main :: IO ()
main = do
  -- End time
  let tf = 10

  -- Dimensions
  let nx = 3
      np = 1

  -- Declare variables
  x <- SX.symVec"x" nx -- state
  p <- SX.symVec"u" np -- control

  -- ODE right hand side function
  let ode = C.vcat
        [ (1 - x ! 1 * x ! 1) * x ! 0 - x ! 1 + p
        , x ! 0
        , x ! 0 * x ! 0 + x ! 1 * x ! 1 + p * p ]
      dae = Map.fromList [("x", x), ("p", p), ("ode", ode)]
      f = Function.new "f" [x, p] [ode]

  -- Number of finite elements
  let n = 100 :: Int

  -- Size of the finite elements
  let h = tf / fromIntegral n

  -- Degree of interpolating polynomial
  let d = 4

  -- Choose collocation points
  let tauRoot = 0 : C.collocationPointsWith d "legendre"

  -- Dimensionless time inside one control interval
  tau <- SX.sym "tau"

  -- For all collocation points: the Lagrange polynomial, evaluated numerically
  let lagrange j = product [(tau - SX.new (tauRoot !! r)) / SX.new (tauRoot !! j - tauRoot !! r) | r <- [0 .. d], r /= j]
      evalAt fn t = head (DM.nonzeros (head (C.apply fn [DM.new t])))
      -- Coefficients of the continuity equation
      dd = [evalAt (Function.new "lfcn" [tau] [lagrange j]) 1 | j <- [0 .. d]]
      -- Coefficients of the collocation equation
      c = [[evalAt (Function.new "tfcn" [tau] [C.tangent (lagrange j) tau]) (tauRoot !! r) | r <- [0 .. d]] | j <- [0 .. d]]

  -- Total number of variables for one finite element
  x0 <- MX.symVec"X0" nx
  pp <- MX.symVec"P" np
  v <- MX.symVec"V" (d * nx)

  -- Get the state at each collocation point
  let xx = x0 : C.vertsplitWith v [r * nx | r <- [0 .. d]]

  -- Get the collocation quations (that define V)
  let vEq = C.vcat
        [ MX.new h * head (C.apply f [xx !! j, pp]) - sum [MX.new (c !! r !! j) * xx !! r | r <- [0 .. d]]
        | j <- [1 .. d] ]

  -- Root-finding function, implicitly defines V as a function of X0 and P
  let vfcn = Function.new "vfcn" [v, x0, pp] [vEq]

  -- Convert to SX to decrease overhead
  let vfcnSx = Function.expand vfcn

  -- Create a implicit function instance to solve the system of equations
  let ifcn = C.rootfinder "ifcn" "newton" vfcnSx
      [vSol] = C.apply ifcn [MX.def, x0, pp]
      xs = x0 : [vSol ! range ((r - 1) * nx) (r * nx) | r <- [1 .. d]]

  -- Get an expression for the state at the end of the finite element
  let xf = sum [MX.new (dd !! r) * xs !! r | r <- [0 .. d]]

  -- Get the discrete time dynamics
  let ff = Function.new "F" [x0, pp] [xf]

  -- Do this iteratively for all finite elements
  let xEnd = iterate (\xk -> head (C.apply ff [xk, pp])) x0 !! n

  -- Fixed-step integrator
  let irkIntegrator = Function.fromDict "irk_integrator" (Map.fromList [("x0", x0), ("p", pp), ("xf", xEnd)]) C.integratorIn C.integratorOut

  -- Create a convensional integrator for reference
  let refIntegrator = C.integratorGrid "ref_integrator" "cvodes" dae 0 tf

  -- Test values
  let x0Val = DM.new [0, 1, 0 :: Double]
      pVal = 0.2 :: DM

  -- Make sure that both integrators give consistent results
  forM_ [irkIntegrator, refIntegrator] $ \fi -> do
    putStrLn "-------"
    putStrLn ("Testing " ++ Function.name fi)
    putStrLn "-------"

    -- Generate a new function that calculates forward and reverse directional derivatives
    let df = Function.factory fi "dF" ["x0", "p", "fwd:x0", "fwd:p", "adj:xf"] ["xf", "fwd:xf", "adj:x0", "adj:p"]
        arg = Map.fromList
          [ ("x0", x0Val), ("p", pVal)
          -- Forward sensitivity analysis, first direction: seed p and x0[0]
          , ("fwd_x0", DM.new [1, 0, 0 :: Double]), ("fwd_p", 1)
          -- Adjoint sensitivity analysis, seed xf[2]
          , ("adj_xf", DM.new [0, 0, 1 :: Double]) ]

    -- Integrate
    res <- C.orThrow (Function.call df arg)

    -- Get the nondifferentiated results
    printf "%30s = %s\n" "xf" (show (res Map.! "xf" :: DM))

    -- Get the forward sensitivities
    printf "%30s = %s\n" "d(xf)/d(p)+d(xf)/d(x0[0])" (show (res Map.! "fwd_xf"))

    -- Get the adjoint sensitivities
    printf "%30s = %s\n" "d(xf[2])/d(x0)" (show (res Map.! "adj_x0"))
    printf "%30s = %s\n" "d(xf[2])/d(p)" (show (res Map.! "adj_p"))
