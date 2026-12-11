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
-- Simulating and optimizing a spring that breaks with DaeBuilder and event handling
-- Joel Andersson, 2024-2025

import qualified Casadi as C
import qualified Casadi.Internal as I
import qualified Casadi.DaeBuilder as DaeBuilder
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi (DM, MX, (!.), (.>), all_)
import Control.Monad (forM_)
import Text.Printf (printf)

-- A Function as an option value
-- (no ToValue instance for wrapped classes: built from Casadi.Internal)
functionValue :: Function.Function -> C.Value
functionValue (I.Function fp) = I.VObject (I.Object fp I.t'Function)

main :: IO ()
main = do
  -- Start with an empty DaeBuilder instance
  dae <- DaeBuilder.new "breaking_spring"

  -- Model variables
  let attrs = Map.fromList
  m <- DaeBuilder.addVarWith dae "m" "parameter" "tunable" (attrs [("start", C.toValue (1 :: Int)), ("description", C.toValue "Mass")])
  v <- DaeBuilder.addWith dae "v" (attrs [("start", C.toValue (-5 :: Int)), ("description", C.toValue "Velocity")])
  x <- DaeBuilder.addWith dae "x" (attrs [("start", C.toValue (-1 :: Int)), ("description", C.toValue "Displacement")])
  k <- DaeBuilder.addVarWith dae "k" "parameter" "tunable" (attrs [("start", C.toValue (2 :: Int)), ("description", C.toValue "Spring constant")])
  c <- DaeBuilder.addVarWith dae "c" "parameter" "tunable" (attrs [("start", C.toValue (0.1 :: Double)), ("description", C.toValue "Damping constant")])
  d <- DaeBuilder.addCausalityWith dae "d" "input" (attrs [("start", C.toValue (0 :: Int)), ("description", C.toValue "Disturbance")])
  f <- DaeBuilder.addWith dae "f" (attrs [("description", C.toValue "Spring force")])
  b <- DaeBuilder.addWith dae "b" (attrs [("type", C.toValue "Boolean"), ("start", C.toValue False), ("description", C.toValue "Is the spring broken?")])

  -- Equations
  xdot <- DaeBuilder.derWith dae x
  vdot <- DaeBuilder.derWith dae v
  DaeBuilder.eq dae xdot v
  DaeBuilder.eq dae f (C.ifElse (C.logicNot b :: MX) (-k * x + d) (0 :: MX))
  DaeBuilder.eq dae vdot ((f - c * v) / m)
  broken <- DaeBuilder.assign dae "b" 1
  DaeBuilder.when dae (x .> 2) [broken]
  DaeBuilder.dispWith dae True

  -- Create an integrator in CasADi for hybrid simulation
  let tgrid = DM.nonzeros (C.linspace (0 :: DM) (4 :: DM) 101)
  tr <- DaeBuilder.transition dae
  fdae <- DaeBuilder.createDefault dae
  let simopts = Map.fromList [("transition", functionValue tr), ("verbose", C.toValue False), ("event_tol", C.toValue (1e-12 :: Double))]
      sim = C.integratorGridWith "sim" "cvodes" fdae 0 tgrid simopts

  -- Disturbance trajectory
  let dTraj = [if i >= 20 && i < 30 then -5 else if i >= 40 && i < 50 then 15 else 0 | i <- [0 .. length tgrid - 1]] :: [Double]

  -- Simulate the system
  x0 <- DaeBuilder.x dae >>= DaeBuilder.start dae
  p0 <- DaeBuilder.p dae >>= DaeBuilder.start dae
  res <- C.orThrow $ Function.call sim $ Map.fromList [("x0", DM.new x0), ("p", DM.new p0), ("u", DM.new dTraj)]

  -- Visualize the solution: print the states instead
  xs <- DaeBuilder.x dae
  putStrLn ("states: " ++ show xs)
  let xf = res Map.! "xf" :: DM
  forM_ [0, 10 .. length tgrid - 1] $ \i ->
    printf "t = %.2f: %s\n" (tgrid !! i) (show (DM.nonzeros (xf !. (all_, fromIntegral i))))
  us <- DaeBuilder.u dae
  putStrLn ("disturbance: " ++ head us)
