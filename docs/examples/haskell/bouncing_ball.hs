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
import qualified Casadi.Internal as I
import qualified Casadi.SX as SX
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi (DM, SX, (!.), all_)
import Control.Monad (forM_)
import Text.Printf (printf)

-- A Function as an option value
-- (no ToValue instance for wrapped classes: built from Casadi.Internal)
functionValue :: Function.Function -> C.Value
functionValue (I.Function fp) = I.VObject (I.Object fp I.t'Function)

main :: IO ()
main = do
  -- Height and velocity of ball
  h <- SX.sym "h"
  v <- SX.sym "v"
  let x = C.vcat [h, v]

  -- ODE right-hand-side
  let hdot = v
      vdot = -9.81
      xdot = C.vcat [hdot, vdot] :: SX

  -- Event indicator, trigger when it becomes negative
  let eventIndicator = h

  -- DAE problem structure, with zero-crossing output
  let dae = Map.fromList [("x", x), ("ode", xdot), ("zero", eventIndicator)]

  -- Event transition function
  let postX = C.vcat [h, -0.8 * v] :: SX
      transition = Function.fromDict "transition" (Map.fromList [("x", x), ("post_x", postX)]) C.eventIn C.eventOut

  -- Create an integrator instance for integrating over 7s
  let tgrid = DM.nonzeros (C.linspace (0 :: DM) (7 :: DM) 100)
      sim = C.integratorGridWith "sim" "cvodes" dae 0 tgrid (Map.fromList [("transition", functionValue transition)])

  -- Simulate with initial height of 5
  simres <- C.orThrow (Function.call sim (Map.fromList [("x0", DM.new [5, 0 :: Double])]))

  -- Visualize the solution: print the height instead
  let hsol = DM.nonzeros ((simres Map.! "xf" :: DM) !. (0, all_))
  forM_ [0, 11 .. length tgrid - 1] $ \k ->
    printf "t = %.4f: h = %.6f\n" (tgrid !! k) (hsol !! k)
