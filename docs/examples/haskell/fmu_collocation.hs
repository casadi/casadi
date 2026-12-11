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
-- Example on how to formulate and solve an optimal control problem using direct collocation.
-- The model is a semi-explicit DAE.
--
-- Based on collocation example by Mario Zanon, Sebastien Gross 2012
-- Reformulated to a semi-explict formulation and modern syntax by Joel Andersson, 2026

import qualified Casadi as C
import qualified Casadi.DaeBuilder as DaeBuilder
import qualified Casadi.DM as DM
import qualified Casadi.MX as MX
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi (DM, MX, Value (..), (!), (!.), all_)
import Control.Monad (foldM, forM, forM_, when)
import Data.List (isSuffixOf)
import System.Directory (copyFile, createDirectoryIfMissing, getCurrentDirectory, getTemporaryDirectory, removeDirectoryRecursive, removeFile, doesDirectoryExist, doesFileExist)
import System.Environment (lookupEnv)
import System.FilePath (takeDirectory, (</>))
import System.Process (callProcess, readCreateProcessWithExitCode, proc, cwd)
import Text.Printf (printf)

inf :: Double
inf = 1 / 0

-- Generate a CasADi FMU from a DaeBuilder instance
exportFmu :: DaeBuilder.DaeBuilder -> IO ()
exportFmu dae = do
  -- Generate FMU
  fmuFiles <- DaeBuilder.exportFmu dae
  putStrLn ("Generated files: " ++ show (Map.keys fmuFiles))
  -- Compile DLL (in Linux)
  fmiHeaders <- maybe "../../external_packages/FMI-Standard-3.0/headers" id <$> lookupEnv "CASADI_FMI_HEADERS"
  name <- DaeBuilder.name dae
  let cfiles = filter (".c" `isSuffixOf`) (Map.keys fmuFiles)
      sofile = name ++ ".so"
  callProcess "gcc" (["--shared", "-fPIC", "-I" ++ fmiHeaders] ++ cfiles ++ ["-o", sofile])
  putStrLn ("Compiled " ++ sofile)
  let files = (sofile, "binaries/x86_64-linux/" ++ sofile) : [(f, a) | (f, VString a) <- Map.toList fmuFiles]
  -- Package into an FMU: stage the files under their archive names, then zip
  let fmuname = name ++ ".fmu"
  stage <- (</> (name ++ "_fmu")) <$> getTemporaryDirectory
  doesDirectoryExist stage >>= \e -> when e (removeDirectoryRecursive stage)
  forM_ files $ \(f, arcname) -> do
    let dest = stage </> arcname
    createDirectoryIfMissing True (takeDirectory dest)
    copyFile f dest
    removeFile f
  fmupath <- (</> fmuname) <$> getCurrentDirectory
  doesFileExist fmupath >>= \e -> when e (removeFile fmupath)
  _ <- readCreateProcessWithExitCode ((proc "zip" ["-q", "-r", fmupath, "."]) {cwd = Just stage}) ""
  removeDirectoryRecursive stage
  putStrLn ("Created FMU: " ++ fmuname)

-- The crane model, built with DaeBuilder and exported as an FMU
craneModel :: IO DaeBuilder.DaeBuilder
craneModel = do
  -- Start with an empty DaeBuilder instance
  dae <- DaeBuilder.new "Crane"

  -- Hard coded constants
  let mL = 1 -- Mass of the load
      mC = 1 -- Mass of the crane
      g = 9.81 -- Gravity
      len = 1 -- Rope/pole length
      inverted = True -- Inverted pendulum on a cart rather than crane with hanging load
      var name attrs = DaeBuilder.addWith dae name (Map.fromList attrs)
      exact s d = [("initial", VString "exact"), ("start", VDouble s), ("description", VString d)]

  -- States
  xL <- var "xL" (exact 0 "Horizontal position of the load")
  y <- var "y" (exact (if inverted then len else -len) "Vertical position of the load")
  xC <- var "xC" (exact 0 "Horizontal position of the crane")
  dxL <- var "dxL" (exact 0 "Horizontal velocity of the load")
  dy <- var "dy" (exact 0 "Vertical velocity of the load")
  dxC <- var "dxC" (exact 0 "Horizontal velocity of the crane")

  -- Input
  u <- DaeBuilder.addCausalityWith dae "u" "input" $ Map.fromList
    [("min", VInt (-2)), ("max", VInt 2), ("start", VInt 0), ("description", VString "Horizontal force applied to the crane")]

  -- Algebraic variables
  t <- var "T" [("initial", VString "approx"), ("start", VDouble (if inverted then g else -g)), ("description", VString "Tension in the rope/pole")]

  -- Ordinary differential equations
  let c v = MX.new (v :: Double)
      ddxL = (xL - xC) / c len * t / c mL
      ddy = c g - y / c len * t / c mL
      ddxC = ((xL - xC) / c len * t - u) / c mC
      der v = DaeBuilder.derWith dae (v :: MX) :: IO MX
  forM_ [(xL, dxL), (y, dy), (xC, dxC), (dxL, ddxL), (dy, ddy), (dxC, ddxC)] $ \(v, rhs) ->
    der v >>= \d -> DaeBuilder.eq dae d rhs

  -- Original algebraic equation
  let res = y ** 2 + (xL - xC) ** 2 - c (len * len)
  putStrLn ("Original residual equation: " ++ show res)

  -- Index reduction: Differentiate with respect to time
  -- In CasADi, the most efficient way to do index reduction it to use forward
  -- mode AD, e.g. us using Jacobian-times-vector products (jtimes):
  -- Using the chain rule we have: d(res)/dt = d(res)/dx * dx/dt
  xIn <- C.vcat <$> DaeBuilder.inputs dae "x"
  ode <- C.vcat <$> DaeBuilder.outputs dae "ode"
  let res1 = C.jtimes res (xIn :: MX) (ode :: MX) :: MX
      res2 = C.jtimes res1 xIn ode :: MX
  putStrLn ("Residual equation after index reduction: " ++ show res2)

  -- Add algebraic equations
  DaeBuilder.eq dae 0 res2

  -- Simulation duration
  DaeBuilder.setStartTime dae 0
  DaeBuilder.setStopTime dae 5

  -- Generate FMU
  exportFmu dae
  pure dae

-- Variables of one control interval
data Interval = Interval {uk :: MX, xc, zc, yc :: [MX], xNext :: MX, gs :: [MX]}

main :: IO ()
main = do
  -- Generate a CasADi FMU (precompiled FMUs: DaeBuilder.newWith "Crane" "./Crane.fmu" ...)
  dae <- craneModel

  -- Display the model
  DaeBuilder.dispWith dae True

  -- DAE right-hand-side function
  ffcn <- DaeBuilder.createIo dae "ffcn" ["x", "z", "u"] ["ode", "alg", "y"]

  -- Variable names
  u <- DaeBuilder.u dae
  x <- DaeBuilder.x dae
  z <- DaeBuilder.z dae
  y <- DaeBuilder.y dae

  -- Refence location for crane and load
  let xref = 0.1

  -- Weight/reference vector: value for the listed names, 0 otherwise
  let pick names sel val = DM.new [if n `elem` sel then val else 0 | n <- names] :: DM

  -- Quadratic cost at the beginning of control intervals
  let xRef = pick x ["xL", "xC"] xref
      yRef = pick y ["xL", "xC"] xref
      xWeights = pick x ["xL", "xC"] 1
      yWeights = pick y ["xL", "xC"] 1

  -- Quadratic cost at final time
  let xfRef = pick x ["xL", "xC"] xref
      yfRef = pick y ["xL", "xC"] xref
      xfWeights = pick x ["xL", "xC", "dxL", "dy"] 1
      yfWeights = pick y ["xL", "xC", "dxL", "dy"] 1

  -- Discretization
  let nk = 50 :: Int -- Number of control intervals
      deg = 4 -- Degree of interpolating polynomial

  -- Size of the finite elements
  let tf = 5
      h = tf / fromIntegral nk

  -- We will use collocation discretization using Legendre roots, cf.
  -- Nonlinear Programming: Concepts, Algorithms, and Applications to Chemical Processes
  -- by Lorenz Biegler (2010).
  -- The roots can be queried from CasADi or looked up in the above textbook
  let tauRoot = C.collocationPointsWith deg "radau"

  -- We can query the coefficient for the interpolating polynomials using a helper function
  -- C: Coefficients for calculating state derivatives
  -- D: Coefficients for calculating state at the end of the interval
  -- B: Coefficients for calculating a quadrature at the end of the interval
  let (cc, dd, _b) = C.collocationCoeff tauRoot
      coef m i j = MX.new (m !. (i, j) :: DM)

  -- Add a variable for the initial state
  x0 <- MX.symVec"X0" (length x)

  -- Loop over all control intervals, constructing the NLP and x, u trajectories
  let interval xk k = do
        -- Symbolic expression for the control for the interval
        ukk <- MX.symVec ("u" ++ show k) (length u)
        -- Declare variables at each collocation point
        cols <- forM [1 .. deg] $ \jj -> do
          xkj <- MX.symVec ("X" ++ show k ++ "_" ++ show jj) (length x) -- Differential state
          zkj <- MX.symVec ("Z" ++ show k ++ "_" ++ show jj) (length z) -- Algebraic variables
          ykj <- MX.symVec ("Y" ++ show k ++ "_" ++ show jj) (length y) -- Output variables
          pure (xkj, zkj, ykj)
        let (xcs, zcs, ycs) = unzip3 cols
            -- Collect the collocation equations
            colloc jj =
              let xdotJ = coef cc 0 (fromIntegral jj) * xk + sum [coef cc (fromIntegral r + 1) (fromIntegral jj) * xcs !! r | r <- [0 .. deg - 1]]
                  [odeJ, algJ, yJ] = C.apply ffcn [xcs !! jj, zcs !! jj, ukk]
              in [MX.new h * odeJ - xdotJ, algJ, yJ - ycs !! jj]
            -- State at the end of the interval
            xkEnd = coef dd 0 0 * xk + sum [coef dd (fromIntegral jj + 1) 0 * xcs !! jj | jj <- [0 .. deg - 1]]
        -- New variable for the state at the end of the interval
        xk1 <- MX.symVec ("X" ++ show (k + 1)) (length x)
        pure Interval {uk = ukk, xc = xcs, zc = zcs, yc = ycs, xNext = xk1, gs = concatMap colloc [0 .. deg - 1] ++ [xkEnd - xk1]} -- Enforce continuity
      step (xk, ivs) k = do
        iv <- interval xk k
        pure (xNext iv, ivs ++ [iv])
  (xEnd, ivs) <- foldM step (x0, []) [0 .. nk - 1]

  -- Cost: states at the start of each interval, outputs at the end of the previous one, final state
  let quad :: MX -> DM -> DM -> MX
      quad v ref wgt = let dv = v - MX.new ref in C.dot dv (MX.new wgt * dv)
      xStarts = x0 : map xNext (init ivs)
      yEnds = [last (yc iv) | iv <- init ivs] -- output at the end of the interval (only correct for Radau)
      j = sum [quad xk xRef xWeights | xk <- xStarts]
        + (if null y then 0 else sum [quad yk yRef yWeights | yk <- yEnds])
        + quad xEnd xfRef xfWeights
        + (if null y then 0 else quad (last (yc (last ivs))) yfRef yfWeights)

  -- Concatenate vectors
  let w = C.vcat (x0 : concat [uk iv : concat [[a, b, c] | (a, b, c) <- zip3 (xc iv) (zc iv) (yc iv)] ++ [xNext iv] | iv <- ivs]) :: MX
      g = C.vcat (concatMap gs ivs) :: MX

  -- Allocate an NLP solver
  let nlp = Map.fromList [("x", w), ("f", j), ("g", g)]
      opts = Map.fromList [("ipopt.max_iter", VInt 100), ("ipopt.tol", VDouble 1e-4)]
      solver = C.nlpsolWith "solver" "ipopt" nlp opts

  -- Create mappings from (X, Z, U) -> (W) and back
  let xAll = C.hcat (x0 : concat [xc iv ++ [xNext iv] | iv <- ivs]) :: MX
      zAll = C.hcat (concatMap zc ivs) :: MX
      uAll = C.hcat (map uk ivs) :: MX
      yAll = C.hcat (concatMap yc ivs) :: MX
      toW = Function.named "to_W" [xAll, zAll, yAll, uAll] [w] ["X", "Z", "Y", "U"] ["W"]
      fromW = Function.named "from_W" [w] [xAll, zAll, yAll, uAll] ["W"] ["X", "Z", "Y", "U"]

  -- Time grids, for the solution
  let tks = [h * fromIntegral k | k <- [0 .. nk]]
      ugrid = take nk tks
      colGrid = [tk + tr * h | tk <- take nk tks, tr <- tauRoot]
      xgrid = 0 : concat [[tk + tr * h | tr <- tauRoot] ++ [tk + h] | tk <- take nk tks]

  -- Variable bounds, initial guess: data structures of correct size, rows set per variable
  let fill v = C.apply fromW [DM.new (v :: Double)]
      [x0d, z0d, y0d, u0d] = fill 0
      [lbXd, lbZd, lbYd, lbUd] = fill (-inf)
      [ubXd, ubZd, ubYd, ubUd] = fill inf
      rows m vals = C.modify m $ \mm -> forM_ (zip [0 :: Int ..] vals) $ \(i, v) -> C.writeAt2 mm (fromIntegral i) all_ (DM.new (v :: Double))
      firstCol m vals = C.modify m $ \mm -> forM_ (zip [0 :: Int ..] vals) $ \(i, v) -> C.writeAt2 mm (fromIntegral i) 0 (DM.new (v :: Double))
      num (VDouble v) = v
      num (VInt v) = fromIntegral v
      num _ = 0
      bounds names = do
        vinit <- map num <$> (DaeBuilder.get dae names :: IO [Value])
        vmin <- DaeBuilder.min dae names :: IO [Double]
        vmax <- DaeBuilder.max dae names :: IO [Double]
        pure (vinit, vmin, vmax)
  -- Initial guess, bounds for control, state, algebraic and output trajectories
  (uinit, umin, umax) <- bounds u
  (xinit, xmin, xmax) <- bounds x
  (zinit, zmin, zmax) <- bounds z
  (yinit, ymin, ymax) <- bounds y
  let x0' = rows x0d xinit
      lbX = firstCol (rows lbXd xmin) xinit
      ubX = firstCol (rows ubXd xmax) xinit

  -- Solve the NLP
  let toW' a b c d = head (C.apply toW [a, b, c, d :: DM])
      w0 = toW' x0' (rows z0d zinit) (rows y0d yinit) (rows u0d uinit)
      lbW = toW' lbX (rows lbZd zmin) (rows lbYd ymin) (rows lbUd umin)
      ubW = toW' ubX (rows ubZd zmax) (rows ubYd ymax) (rows ubUd umax)
  sol <- C.orThrow $ Function.call solver $ Map.fromList [("x0", w0), ("lbx", lbW), ("ubx", ubW), ("lbg", 0), ("ubg", 0)]
  let [xopt, zopt, yopt, uopt] = C.apply fromW [sol Map.! "x" :: DM]

  -- Variables to plot: print the trajectories at a few grid points instead
  putStrLn ("Optimal cost: " ++ show (sol Map.! "f"))
  let showTraj label i n grid m = do
        let v = DM.nonzeros (m !. (fromIntegral i, all_) :: DM)
            pts = [printf "t=%.4f: %.6f" (grid !! k) (v !! k) | k <- [0, length v `div` 2, length v - 1]] :: [String]
        printf "%s[%d]: %s: %s\n" (label :: String) (i :: Int) (n :: String) (foldr1 (\a b -> a ++ ", " ++ b) pts)
  forM_ (zip [0 ..] x) $ \(i, n) -> showTraj "x" i n xgrid xopt
  forM_ (zip [0 ..] z) $ \(i, n) -> showTraj "z" i n colGrid zopt
  forM_ (zip [0 ..] y) $ \(i, n) -> showTraj "y" i n colGrid yopt
  forM_ (zip [0 ..] u) $ \(i, n) -> showTraj "u" i n ugrid uopt
