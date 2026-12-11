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
import qualified Casadi.SX as SX
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi (DM, SX, (!), (!.))
import Control.Monad (forM_)

main :: IO ()
main = do
  -- Excercise 1, chapter 10 from Larry Biegler's book
  putStrLn "program started"

  -- Test with different number of elements
  forM_ [1 .. 10 :: Int] $ \n -> do
    putStrLn ("N =  " ++ show n)

    -- Degree of interpolating polynomial
    let kk = 2 :: Int

    -- Legrandre roots
    let tauRoot = [0, 0.211325, 0.788675] :: [Double]

    -- Radau roots (K=3)
    -- tauRoot = [0, 0.155051, 0.644949, 1]

    -- Time
    t <- SX.sym "t"

    -- Differential equation
    z <- SX.sym "z"
    let f = Function.new "dz_dt" [z] [z * z - 2 * z + 1]
        z0 = -3

    -- Analytic solution
    let _zAnalytic = Function.new "z_analytic" [t] [(4 * t - 3) / (3 * t + 1)]

    -- Collocation point
    tau <- SX.sym "tau"

    -- Step size
    let h = 1 / fromIntegral n :: Double

    -- Get the coefficients of the continuity and collocation equations
    let lagrange j = product [(tau - SX.new (tauRoot !! k)) / SX.new (tauRoot !! j - tauRoot !! k) | k <- [0 .. kk], k /= j]
        -- Evaluate at end for coefficients of continuity equation
        dList = [head (C.apply (Function.new "lfcn" [tau] [lagrange j]) [1 :: DM]) | j <- [0 .. kk]]
        -- Differentiate and evaluate at collocation points
        cRows = [[DM.toDouble (head (C.apply (Function.new "tfcn" [tau] [C.tangent (lagrange j) tau]) [DM.new (tauRoot !! k)])) | k <- [0 .. kk]] | j <- [0 .. kk]]
        d = C.vcat dList :: DM
        c = DM.new cRows
    putStrLn ("C =  " ++ show c)
    putStrLn ("D =  " ++ show d)

    -- Collocated states
    zz <- SX.symMat"Z" n (kk + 1)

    -- Construct the NLP
    let x = C.vec (SX.t zz) :: SX
        at2 i j = zz !. (fromIntegral i, fromIntegral j)
        dm2 i j = SX.new (c !. (fromIntegral i, fromIntegral j))
        interval i =
          -- Add collocation equations to NLP
          [ SX.new h * head (C.apply f [at2 i k]) - sum [at2 i j * dm2 j k | j <- [0 .. kk]] | k <- [1 .. kk]]
          -- Add continuity equation to NLP
          ++ [at2 (i + 1) 0 - sum [SX.new (d ! fromIntegral j) * at2 i j | j <- [0 .. kk]] | i < n - 1]
        g = C.vcat (concatMap interval [0 .. n - 1]) :: SX
    putStrLn ("g =  " ++ show g)

    -- NLP
    let nlp = Map.fromList [("x", x), ("f", (x ! 0) ** 2), ("g", g)]

    -- ## ----
    -- ## SOLVE THE NLP
    -- ## ----

    -- NLP solver options
    let opts = Map.fromList [("ipopt.tol", C.toValue (1e-10 :: Double))]

    -- Allocate an NLP solver and buffer
    let solver = C.nlpsolWith "solver" "ipopt" nlp opts

    -- Initial condition, bounds on x
    let nx = SX.nnz x
        x0 = replicate nx 0
        lbx = z0 : replicate (nx - 1) (-100)
        ubx = z0 : replicate (nx - 1) 100

    -- Bounds on the constraints, solve the problem
    res <- C.orThrow $ Function.call solver $ Map.fromList
      [("x0", DM.new (x0 :: [Double])), ("lbx", DM.new (lbx :: [Double])), ("ubx", DM.new (ubx :: [Double])), ("lbg", 0), ("ubg", 0)]

    -- ## Print the time points
    let tOpt = [h * (fromIntegral i + tauRoot !! j) | i <- [0 .. n - 1], j <- [0 .. kk]]
    putStrLn ("time points:  " ++ show tOpt)

    -- Print the optimal cost
    putStrLn ("optimal cost:  " ++ show (DM.toDouble (res Map.! "f")))

    -- Print the optimal solution
    putStrLn ("optimal solution:  " ++ show (DM.nonzeros (res Map.! "x")))
