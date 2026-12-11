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
-- In this example, we fit a nonlinear model to measurements
--
-- This example uses more advanced constructs than the vdp* examples:
-- Since the number of control intervals is potentially very large here,
-- we use memory-efficient Map and MapAccum, in combination with
-- codegeneration.
--
-- We will be working with a 2-norm objective:
-- || y_measured - y_simulated ||_2^2
--
-- This form is well-suited for the Gauss-Newton Hessian approximation.

import qualified Casadi as C
import qualified Casadi.MX as MX
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Casadi.Importer as Importer
import qualified Casadi.Internal as I
import qualified Data.Map.Strict as Map
import Casadi (DM, MX, Value, (!), (!.), all_, from, upto)
import Control.Monad (unless)
import Data.Bits (shiftR)
import Data.Word (Word64)

-- Uniform random numbers in [0, 1) (stands in for numpy.random.random)
random :: Int -> Word64 -> [Double]
random n seed = take n (map toUnit (tail (iterate lcg seed)))
  where
    lcg s = s * 6364136223846793005 + 1442695040888963407
    toUnit s = fromIntegral (s `shiftR` 11) / 2 ^ (53 :: Int)

-- A function as an option value
functionValue :: Function.Function -> Value
functionValue (I.Function fp) = I.VObject (I.Object fp I.t'Function)

main :: IO ()
main = do
  -- ############ SETTINGS #####################
  let n = 10000 -- Number of samples
      fs = 610.1 :: Double -- Sampling frequency [hz]
      paramTruth = DM.new [5.625e-6, 2.3e-4, 1, 4.69 :: Double]
      paramGuess = DM.new [5, 2, 1, 5 :: Double]
      scale = DM.new [1e-6, 1e-4, 1, 1 :: Double]

  -- ############ MODELING #####################
  y <- MX.sym "y"
  dy <- MX.sym "dy"
  u <- MX.sym "u"
  let states = C.vcat [y, dy]
      controls = u
  m <- MX.sym "M"
  c <- MX.sym "c"
  k <- MX.sym "k"
  kNl <- MX.sym "k_NL"
  let params = C.vcat [m, c, k, kNl]
      rhs = C.vcat [dy, (u - kNl * y ** 3 - k * y - c * dy) / m]

  -- Form an ode function
  let ode = Function.new "ode" [states, controls, params] [rhs]

  -- ############ Creating a simulator ##########
  let nStepsPerSample = 10 :: Int
      dt = MX.new (1 / fs / fromIntegral nStepsPerSample)

  -- Build an integrator for this system: Runge Kutta 4 integrator
  let f s = head (C.apply ode [s, controls, params])
      k1 = f states
      k2 = f (states + dt / 2 * k1)
      k3 = f (states + dt / 2 * k2)
      k4 = f (states + dt * k3)
      statesFinal = states + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)

  -- Create a function that simulates one step propagation in a sample
  let oneStep = Function.new "one_step" [states, controls, params] [statesFinal]
      x = foldl (\xi _ -> head (C.apply oneStep [xi, controls, params])) states [1 .. nStepsPerSample]

  -- Create a function that simulates all step propagation on a sample
  let oneSample = Function.new "one_sample" [states, controls, params] [x]

  -- ############ Simulating the system ##########
  let allSamples = Function.mapaccumNamed oneSample "all_samples" n

  -- Choose an excitation signal
  let uData = 0.1 * DM.new (random n 0)
      x0 = DM.new [0, 0 :: Double]
      [xMeasured] = C.apply allSamples [x0, uData, C.repmatWith paramTruth 1 n]
      yData = DM.t (xMeasured !. (0, all_))

  -- You may add some noise here
  --y_data+= 0.001*numpy.random.random(N)
  -- When noise is absent, the fit will be perfect.

  -- Use just-in-time compilation to speed up the evaluation
  hasClang <- Importer.hasPlugin "clang"
  hasShell <- Importer.hasPlugin "shell"
  (withJit, compiler) <-
    if hasClang then pure (True, "clang")
    else if hasShell then do
      putStrLn "WARNING: on Windows, JIT may require a special environment cfr https://github.com/casadi/casadi/wiki/FAQ:-how-to-perform-jit-for-function-evaluations-of-my-optimization-problem%3F"
      pure (True, "shell")
    else do
      putStrLn "WARNING; running without jit. This may result in very slow evaluation times"
      pure (False, "")
  let jitOpts = [("jit", C.toValue withJit), ("compiler", C.toValue compiler)]

  -- ############ Create a Gauss-Newton solver ##########
  let gaussNewton e nlp v = do
        sigma <- MX.sym "sigma"
        let j = C.jacobian e v
            h = C.triu (C.mtimes (MX.t j) j)
            hessLag = Function.fromDictWith "nlp_hess_l"
              (Map.fromList [("x", v), ("lam_f", sigma), ("hess_gamma_x_x", sigma * h)])
              ["x", "p", "lam_f", "lam_g"] ["hess_gamma_x_x"] (Map.fromList jitOpts)
            opts = Map.fromList (("hess_lag", functionValue hessLag) : jitOpts)
        pure (C.nlpsolWith "solver" "ipopt" nlp opts)

  -- ############ Identifying the simulated system: single shooting strategy ##########

  -- Note, it is in general a good idea to scale your decision variables such
  -- that they are in the order of ~0.1..100
  let paramsScaled = params * MX.new scale
      [xSymbolic] = C.apply allSamples [MX.new x0, MX.new uData, C.repmatWith paramsScaled 1 n]
      e = MX.new yData - MX.t (xSymbolic !. (0, all_))
      nlp = Map.fromList [("x", params), ("f", 0.5 * C.dot e e)]
  solver <- gaussNewton e nlp params
  sol <- C.orThrow (Function.call solver (Map.fromList [("x0", paramGuess)]))
  print ((sol Map.! "x") * scale)
  unless (DM.toDouble (C.normInf ((sol Map.! "x") * scale - paramTruth)) < 1e-8) $ fail "single shooting fit"

  -- ############ Identifying the simulated system: multiple shooting strategy ##########

  -- All states become decision variables
  xs <- MX.symMat"X" 2 n
  let [xn] = C.apply (Function.mapWith oneSample n "openmp") [xs, MX.new (DM.t uData), C.repmatWith paramsScaled 1 n]
      gaps = xn !. (all_, upto (-1)) - xs !. (all_, from 1)
      e2 = MX.new yData - MX.t (xn !. (0, all_))
      v = C.vvcat [params, xs]
      nlp2 = Map.fromList [("x", v), ("f", 0.5 * C.dot e2 e2), ("g", C.vec gaps)]

  -- Multipleshooting allows for careful initialization
  let yd = (yData ! from 1 - yData ! upto (-1)) * DM.new fs
      xGuess = DM.t (C.hcat [yData, C.vcat [yd, yd ! (-1)]])
      x0ms = C.vvcat [paramGuess, xGuess]
  solver2 <- gaussNewton e2 nlp2 v
  sol2 <- C.orThrow (Function.call solver2 (Map.fromList [("x0", x0ms), ("lbg", 0), ("ubg", 0)]))
  print ((sol2 Map.! "x") ! upto 4 * scale)
  unless (DM.toDouble (C.normInf ((sol2 Map.! "x") ! upto 4 * scale - paramTruth)) < 1e-8) $ fail "multiple shooting fit"
