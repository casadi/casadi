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
-- casadi.tools structures (struct_symSX, struct_SX) are not available in Haskell:
-- the states, controls and parameters are plain symbolic vectors of named scalars.
-- The remainder of the Python original (ControlSimulator, covariance propagation)
-- is commented out there and is not ported.

import qualified Casadi as C
import qualified Casadi.SX as SX
import qualified Casadi.DM as DM
import Casadi ((!))

main :: IO ()
main = do
  -- System states
  let stateKeys = ["x", "y", "dx", "dy"]
  [x, y, dx, dy] <- mapM SX.sym stateKeys
  let states = C.vcat [x, y, dx, dy]

  -- System controls
  [u, v] <- mapM SX.sym ["u", "v"]
  let controls = C.vcat [u, v]

  -- System parameters
  [k, c, beta] <- mapM SX.sym ["k", "c", "beta"]
  let parameters = C.vcat [k, c, beta]

  -- Provide some numerical values
  let parameters_ = C.modify (DM.zerosWith 3 1) $ \p -> do
        C.writeAt p 0 10 -- k
        C.writeAt p 2 1 -- beta
        C.writeAt p 1 1 -- c

  let vel = C.vcat [dx, dy]
      p = C.vcat [x, y]
      q = C.vcat [u, v]

  -- System dynamics
  let f = -k * (p - q) - beta * v * sqrt (C.sumsqr vel + c ** 2)

  -- System right hand side
  let rhs = C.vcat [dx, dy, f ! 0, f ! 1]

  putStrLn ("states: " ++ show stateKeys ++ " = " ++ show states)
  putStrLn ("controls: " ++ show controls)
  putStrLn ("parameters: " ++ show parameters)
  putStrLn ("parameters_: " ++ show parameters_)
  putStrLn ("rhs: " ++ show rhs)
