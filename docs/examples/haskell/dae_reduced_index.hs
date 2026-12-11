-- BLOCKED: dae_reduce_index and dae_map_semi_expl get no typed function ("candidates differ in their
-- outputs": SX and MX variants with several outputs); called here through raw Casadi.Internal entries.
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
import Casadi (DM, SX, Value, (!.), all_)
import Control.Monad (forM_)
import Text.Printf (printf)

type Dict = Map.Map String Value

-- Workarounds: the untyped entries, with the outputs of the SX variants
daeReduceIndex :: Map.Map String SX -> Dict -> (Map.Map String SX, Dict)
daeReduceIndex dae opts = I.pureCall I.e'dae_reduce_index [I.arg dae, I.arg opts] 2 $ \o -> case o of
  (a : b : _) -> (,) <$> I.take1 a <*> I.take1 b
  _ -> I.missingOutput

daeMapSemiExpl :: Map.Map String SX -> Map.Map String SX -> (Map.Map String SX, Function.Function, Function.Function)
daeMapSemiExpl dae red = I.pureCall I.e'dae_map_semi_expl [I.arg dae, I.arg red] 3 $ \o -> case o of
  (a : b : c : _) -> (,,) <$> I.take1 a <*> I.take1 b <*> I.take1 c
  _ -> I.missingOutput

-- Largest absolute entry of each row of a matrix
maxAbsRows :: DM -> [Double]
maxAbsRows m = [maximum (0 : map abs (DM.nonzeros (m !. (fromIntegral i, all_)))) | i <- [0 .. DM.size1 m - 1]]

call :: Function.Function -> Map.Map String DM -> IO (Map.Map String DM)
call f = C.orThrow . Function.call f

main :: IO ()
main = do
  -- Pendulum: point mass on massless rod
  -- x'' = T*x, y'' = T*y-g, x**2+y**2-L**2
  --
  --
  --     .
  --  L /
  --   /
  --  /
  -- o (x,y)
  --
  x <- SX.sym "x" -- horizontal position of point
  y <- SX.sym "y" -- vertical position of point
  dx <- SX.sym "dx"
  dy <- SX.sym "dy"
  u <- SX.sym "u" -- helper states to bring second order system to first order
  v <- SX.sym "v"
  du <- SX.sym "du"
  dv <- SX.sym "dv"

  -- Force
  t <- SX.sym "T"
  let l = 1
      g = 9.81
      alg = C.vcat [dx - u, dy - v, du - t * x, dv - t * y + g, x ** 2 + y ** 2 - l * l]

  -- Implicit differential states
  let xImpl = C.vcat [x, y, u, v] :: SX
  -- Derivatives of implict differential states
      dxImpl = C.vcat [dx, dy, du, dv]
      dae = Map.fromList [("x_impl", xImpl), ("dx_impl", dxImpl), ("z", t), ("alg", alg)]

  -- Perform index reduction
  let (daeReduced, stats) = daeReduceIndex dae Map.empty
  putStrLn "We had an index 3 system (reduced to index 1 now)"
  print stats
  putStrLn "Here's the reduced DAE:"
  print daeReduced
  putStrLn "Notice how the algebraic equation now contains a second derivative of x**2+y**2-L**2"
  putStrLn "Also note how x**2+y**2-L**2 and its first derivate are absent from the algebraic equations."
  putStrLn "Both are kept in 'I' though: the resulting DAE invariants."

  -- The DAE is not yet in a form that CasADi integrator can handle (semi-explicit).
  -- Let's convert it, ad obtain some adaptors
  let (daeSe, stateToOrig, phi) = daeMapSemiExpl dae daeReduced
      grid = DM.nonzeros (C.linspace (0 :: DM) (5 :: DM) 1000 :: DM)
      intg = C.integratorGrid "intg" "idas" daeSe 0 grid

  -- Before we can integrate, we need a consistant initial guess
  -- Let's say we start at y=-0.5, dx=-0.1;
  -- consistency equations should automatically identify everything else

  -- Encode the desire to only enforce y and dx
  let free = 0 -- default
      force = -1
      initStrength = Map.fromList
        [("x_impl", DM.new [free, force, free, free :: Double]), ("dx_impl", DM.new [force, free, free, free :: Double]), ("z", DM.new [free :: Double])]

  -- Obtain a generating Function for initial guesses
  let initGen = C.daeInitGenWith dae daeReduced "ipopt" initStrength Map.empty

  let blank = 0 -- Will not be enforced but still used as initial guess
      -- suggest to initialize with the left-hanging solution by having x=-1 as initial guess
      initial = Map.fromList
        [("x_impl", DM.new [-1, -0.5, blank, blank :: Double]), ("dx_impl", DM.new [-0.1, blank, blank, blank :: Double]), ("z", DM.new (blank :: Double))]

  xz0 <- call initGen initial
  putStrLn "We have a consistent initial guess now to feed to the integrator:"
  print xz0

  putStrLn "Look, we found that force in the pendulum at t=0 equals:"
  s0 <- call stateToOrig (Map.fromList [("xf", xz0 Map.! "x0"), ("zf", xz0 Map.! "z0")])
  print (s0 Map.! "z")

  putStrLn "A consistent initial guess should make the invariants zero (up to solver precision):"
  phi0 <- call phi (Map.fromList [("x", xz0 Map.! "x0"), ("z", xz0 Map.! "z0")])
  print phi0

  -- Integrate and get resultant xf,zf on grid
  sol <- call intg xz0
  print (DM.size1 (sol Map.! "xf"), DM.size2 (sol Map.! "xf"))

  -- Solution projected into original DAE space
  solOrig <- call stateToOrig (Map.fromList [("xf", sol Map.! "xf"), ("zf", sol Map.! "zf")])

  -- We can see the large-angle pendulum motion play out well in the u state
  let names = map SX.name (C.vertsplit xImpl :: [SX])
  putStrLn (show names ++ " at t = 5: " ++ show (solOrig Map.! "x_impl" !. (all_, -1)))

  -- A perfect integrator will perfectly preserve the values of the invariants over time
  -- Integrator errors make the invariants drift in practice
  -- This is not a detail; the pendulum length is in fact growing!
  err <- call phi (Map.fromList [("x", sol Map.! "xf"), ("z", sol Map.! "zf")])
  putStrLn ("Invariants at t = 5: " ++ show (err Map.! "I" !. (all_, -1)))

  -- There are some techniques to avoid the drifting of invariants associated with index reduction
  --  - Method of Dummy Derviatives (not implemented)
  --    hard implementation details: may need to switch between different choices online
  --     -> integration in parts triggered by zero-crossing events
  --  - Stop the integration every once in a while and project back (not implemented)
  --  - Baumgarte stabilization (implemented): build into the equations a form of continuous feedback that brings back deviations in invariants back into the origin

  -- Demonstrate Baumgarte stabilization with a pole of -1.
  -- Drift is absent now.
  let (daeReducedB, _) = daeReduceIndex dae (Map.fromList [("baumgarte_pole", C.toValue (-1 :: Int))])
      (daeSeB, _, phiB) = daeMapSemiExpl dae daeReducedB
      intgB = C.integratorGrid "intg" "idas" daeSeB 0 grid
      initGenB = C.daeInitGenWith dae daeReducedB "ipopt" initStrength Map.empty
  xz0B <- call initGenB initial
  solB <- call intgB xz0B
  errB <- call phiB (Map.fromList [("x", solB Map.! "xf"), ("z", solB Map.! "zf")])
  putStrLn ("Invariants at t = 5 with Baumgarte pole=-1: " ++ show (errB Map.! "I" !. (all_, -1)))

  -- Sweep across different integrator precisions and Baumgarte poles.
  -- The choice of pole is not really straightforward
  let abstolDefault = 1e-8
      reltolDefault = 1e-6
  forM_ [-0.1, -1, -10 :: Double] $ \pole -> forM_ [0.1, 1, 10 :: Double] $ \precision -> do
    let (daeRed, _) = daeReduceIndex dae (Map.fromList [("baumgarte_pole", C.toValue pole)])
        (daeS, _, ph) = daeMapSemiExpl dae daeRed
        intgP = C.integratorGridWith "intg" "idas" daeS 0 grid
          (Map.fromList [("abstol", C.toValue (abstolDefault * precision)), ("reltol", C.toValue (reltolDefault * precision))])
        gen = C.daeInitGenWith dae daeRed "ipopt" initStrength
          (Map.fromList [("ipopt.print_level", C.toValue (0 :: Int)), ("print_time", C.toValue False)])
    xz <- call gen initial
    s <- call intgP xz
    e <- call ph (Map.fromList [("x", s Map.! "xf"), ("z", s Map.! "zf")])
    st <- Function.stats intgP
    printf "pole=%.1f, abstol=%.0e => nfevals=%s, max |I| = %s\n" pole (abstolDefault * precision)
      (show (st Map.! "nfevals")) (show (maxAbsRows (e Map.! "I")))
