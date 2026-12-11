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
-- For documentation about this examples, check http://docs.casadi.org/documents/mhe_spring_damper.pdf
--
-- The Python original uses casadi.tools structures (struct_symSX) for the
-- horizon; here the decision variables and parameters are plain matrices,
-- concatenated with vcat/vec and split again with reshape.

import qualified Casadi as C
import qualified Casadi.SX as SX
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi (DM, SX, (!), (!.), all_, range, from, upto)
import Control.Monad (foldM, when)
import Data.Bits (shiftR)
import Data.Word (Word64)

-- Normally distributed random numbers (stand in for numpy.random.randn), as in the Rust port
uniform :: Word64 -> (Double, Word64)
uniform s = ((fromIntegral (s' `shiftR` 11) + 0.5) / 2 ^ (53 :: Int), s')
  where s' = s * 6364136223846793005 + 1442695040888963407

randn :: Int -> Int -> Word64 -> (DM, Word64)
randn n m s0 = (DM.new rows, s1)
  where
    (vals, s1) = go (n * m) s0
    rows = [take m (drop (r * m) vals) | r <- [0 .. n - 1]]
    go 0 s = ([], s)
    go k s =
      let (u1, sa) = uniform s
          (u2, sb) = uniform sa
          (rest, sc) = go (k - 1) sb
      in (sqrt (-2 * log u1) * cos (2 * pi * u2) : rest, sc)

-- The filter between two steps
data Mhe = Mhe {cov :: DM, x0 :: DM, solX :: DM, solW :: DM, estX :: DM, estW :: DM}

main :: IO ()
main = do
  -- Settings of the filter
  let n = 10 :: Int -- Horizon length
      dt :: Fractional a => a
      dt = 0.05 -- Time step
      sigmaP = 0.005 -- Standard deviation of the position measurements
      sigmaW = 0.1 -- Standard deviation for the process noise
      r = DM.new (1 / (sigmaP * sigmaP) :: Double) -- resulting weighting matrix for the position measurements
      q = DM.new (1 / (sigmaW * sigmaW) :: Double) -- resulting weighting matrix for the process noise
      nsimulation = 1000 :: Int -- Lenght of the simulation

  -- Parameters of the system
  let m = 1 -- The weight of the mass
      k = 1 -- The spring constant
      c = 0.5 -- The damping of the system

  -- The state
  x <- SX.sym "x"
  dx <- SX.sym "dx"
  let states = C.vcat [x, dx] :: SX -- Full state vector of the system: position x and velocity dx
      nstates = SX.nnz states -- Number of states

  -- The control input
  fIn <- SX.sym "F" -- Full control vector of the system: Input force F
  let controls = fIn

  -- Disturbances
  w <- SX.sym "w" -- Process noise vector
  let disturbances = w
      ndisturbances = SX.nnz disturbances -- Number of disturbances

  -- Measurements
  let nmeas = 1 -- Number of measurements: y

  -- Degrees of freedom for the optimizer
  xs <- SX.symMat"X" nstates n
  ws <- SX.symMat"W" ndisturbances (n - 1)
  let shooting = C.vcat [C.vec xs, C.vec ws] :: SX

  -- Fixed parameters for the optimizer
  us <- SX.symMat"U" 1 (n - 1)
  ys <- SX.symMat"Y" nmeas n
  s <- SX.symMat"S" nstates nstates
  x0s <- SX.symVec"x0" nstates
  let parameters = C.vcat [C.vec us, C.vec ys, C.vec s, x0s] :: SX

  -- Numeric counterparts
  let paramsNum u y sm xx0 = C.vcat [C.vec u, C.vec y, C.vec sm, xx0] :: DM
      splitShooting v =
        let nx = nstates * n
        in (C.reshape (v ! upto nx) nstates n, C.reshape (v ! from nx) ndisturbances (n - 1)) :: (DM, DM)

  -- Define the ODE right hand side
  let rhs = C.vcat [dx, (-k * x - c * dx + fIn) / m + w] :: SX
      f = Function.new "f" [states, controls, disturbances] [rhs]

  -- Build an integrator for this system: Runge Kutta 4 integrator
  let ap1 g as = head (C.apply g as)
      k1 = ap1 f [states, controls, disturbances]
      k2 = ap1 f [states + dt / 2 * k1, controls, disturbances]
      k3 = ap1 f [states + dt / 2 * k2, controls, disturbances]
      k4 = ap1 f [states + dt * k3, controls, disturbances]
      states1 = states + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
      phi = Function.named "phi" [states, controls, disturbances] [states1] ["x", "u", "d"] ["x1"]
      phiJac = Function.factory phi "PHI" ["x", "u", "d"] ["jac:x1:x"]

  -- Define the measurement system
  let h = Function.named "h" [states] [x] ["x"] ["y"] -- We have measurements of the position
      hJac = Function.factory h "H" ["x"] ["jac:y:x"]

  -- Build the objective: first the arrival cost, next the cost for the measurement noise,
  -- and also the cost for the process noise
  let col mat i = mat !. (all_, fromIntegral i)
      ex0 = col xs (0 :: Int) - x0s
      arrival = C.mtimesList [SX.t ex0, s, ex0] :: SX
      measurement i = let vm = ap1 h [col xs i] - col ys i in C.mtimesList [SX.t vm, SX.new r, vm] :: SX
      process i = C.mtimesList [SX.t (col ws i), SX.new q, col ws i] :: SX
      obj = arrival + sum (map measurement [0 .. n - 1]) + sum (map process [0 .. n - 2])

  -- Build the multiple shooting constraints
  let g = [col xs (i + 1) - ap1 phi [col xs i, col us i, col ws i] | i <- [0 .. n - 2]]

  -- Formulate the NLP
  let nlp = Map.fromList [("x", shooting), ("p", parameters), ("f", obj), ("g", C.vcat g)]

  -- Make a simulation to create the data for the problem
  let t = [fromIntegral i * dt | i <- [0 .. nsimulation - 1]] -- Time grid
      uList = [if i >= nsimulation `div` 2 then 0 else cos ti | (i, ti) <- zip [0 ..] (init t)]
      simulatedU = DM.t (DM.new uList) -- control input for the simulation
      (noiseW, seed1) = randn ndisturbances (nsimulation - 1) 0
      simulatedW = DM.new sigmaW * noiseW -- Process noise for the simulation
      step xi i = ap1 phi [xi, col simulatedU i, col simulatedW i]
      simulatedX = C.hcat (scanl step (DM.new [1, 0 :: Double]) [0 .. nsimulation - 2]) :: DM

  -- Create the measurements from these states, and add noise the the position measurements
  let (noiseY, seed2) = randn nmeas nsimulation seed1
      simulatedY = C.hcat [ap1 h [col simulatedX i] | i <- [0 .. nsimulation - 1]] + DM.new sigmaP * noiseY :: DM

  -- The initial estimate and related covariance, which will be used for the arrival cost
  let sigmaX0 = 0.01
      (noiseX0, _) = randn nstates 1 seed2
      p0 = DM.new (sigmaX0 * sigmaX0) * DM.eye nstates
      x00 = col simulatedX (0 :: Int) + DM.new sigmaX0 * noiseX0

  -- Create the solver
  let opts = Map.fromList [("ipopt.print_level", C.toValue (0 :: Int)), ("print_time", C.toValue False), ("ipopt.max_iter", C.toValue (100 :: Int))]
      nlpsol = C.nlpsolWith "nlpsol" "ipopt" nlp opts
      solve curU curY curS xx0 initX initW = do
        res <- C.orThrow $ Function.call nlpsol $ Map.fromList
          [("p", paramsNum curU curY curS xx0), ("x0", C.vcat [C.vec initX, C.vec initW]), ("lbg", 0), ("ubg", 0)]
        pure (splitShooting (res Map.! "x"))
      cols mat a b = mat !. (all_, range a b)
      setCols mat a b v = C.modify mat (\mm -> C.writeAt2 mm all_ (range a b) v)

  -- For the first instance we run the filter, we need to initialize it.
  (sx0, sw0) <- solve (cols simulatedU 0 (n - 1)) (cols simulatedY 0 n) (C.inv p0) x00 (cols simulatedX 0 n) (DM.zerosWith ndisturbances (n - 1))
  let start = Mhe p0 x00 sx0 sw0
        (setCols (DM.zerosWith nstates nsimulation) 0 n sx0)
        (setCols (DM.zerosWith ndisturbances (nsimulation - 1)) 0 (n - 1) sw0)

  -- Now make a loop for the rest of the simulation
  let mheStep st i = do
        -- Update the arrival cost, using linearisations around the estimate of MHE at the beginning of the horizon (according to the 'Smoothed EKF Update'): first update the state and covariance with the measurement that will be deleted, and next propagate the state and covariance because of the shifting of the horizon
        nlpStats <- Function.stats nlpsol
        putStrLn ("step " ++ show i ++ "/" ++ show (nsimulation - n) ++ " (" ++ show (nlpStats Map.! "return_status") ++ ")")
        let prevU = cols simulatedU (i - 1) (i + n - 2)
            prevY = cols simulatedY (i - 1) (i + n - 1)
            sx = col (solX st) (0 :: Int)
            h0Jac = ap1 hJac [sx]
            kk = C.mtimesList [cov st, DM.t h0Jac, C.inv (C.mtimesList [h0Jac, cov st, DM.t h0Jac] + r)] :: DM
            p1 = C.mtimes (DM.eye nstates - C.mtimes kk h0Jac) (cov st) :: DM
            h0 = ap1 h [sx]
            xa = x0 st + C.mtimes kk (col prevY (0 :: Int) - h0 - C.mtimes h0Jac (x0 st - sx))
            xb = ap1 phi [xa, col prevU (0 :: Int), col (solW st) (0 :: Int)]
            ff = ap1 phiJac [sx, col prevU (0 :: Int), col (solW st) (0 :: Int)]
            p2 = C.mtimesList [ff, p1, DM.t ff] + C.inv q :: DM
        -- Get the measurements and control inputs
        let curU = cols simulatedU i (i + n - 1)
            curY = cols simulatedY i (i + n)
        -- Initialize the system with the shifted solution: the disturbances shifted, the last node zero;
        -- the states shifted, the last node by a forward simulation
            initW = C.hcat [cols (estW st) i (i + n - 2), DM.zerosWith ndisturbances 1] :: DM
            initX0 = cols (estX st) i (i + n - 1)
            phi0 = ap1 phi [col initX0 (n - 2), curU ! (-1), initW ! (-1)]
            initX = C.hcat [initX0, phi0] :: DM
        -- And now initialize the solver and solve the problem
        (sx', sw') <- solve curU curY (C.inv p2) xb initX initW
        -- Now get the state estimate. Note that we are only interested in the last node of the horizon
        pure st
          { cov = p2, x0 = xb, solX = sx', solW = sw'
          , estX = setCols (estX st) (n - 1 + i) (n + i) (col sx' (n - 1))
          , estW = setCols (estW st) (n - 2 + i) (n - 1 + i) (col sw' (n - 2))
          }
  final <- foldM mheStep start [1 .. nsimulation - n]

  -- Plot the results (printed instead)
  let estimatedX = estX final
  putStrLn ("Estimated position (last 5): " ++ show (estimatedX !. (0, from (nsimulation - 5))))
  putStrLn ("Real position (last 5):      " ++ show (simulatedX !. (0, from (nsimulation - 5))))
  let err = estimatedX !. (0, all_) - simulatedX !. (0, all_)
      e2 = C.mtimes err (DM.t err) :: DM
  print e2
  when (DM.toDouble e2 >= 0.01) $ fail "estimation error too large"
