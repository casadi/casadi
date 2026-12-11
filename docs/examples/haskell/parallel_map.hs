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
import qualified Casadi.MX as MX
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import Casadi ((!), DM)
import Control.Exception (evaluate)
import GHC.Clock (getMonotonicTime)
import Text.Printf (printf)

-- Wall time of evaluating a numeric result
timed :: String -> DM -> IO ()
timed what out = do
  t0 <- getMonotonicTime
  _ <- evaluate out
  t1 <- getMonotonicTime
  printf "evaluated %s in %.3f seconds\n" what (t1 - t0)

main :: IO ()
main = do
  putStrLn "importing casadi..."

  -- number of inputs to evaluate in parallel
  let n = 300 :: Int

  -- dummy input
  let dummyInput = DM.new [2 * pi * fromIntegral k / fromIntegral (n - 1) | k <- [0 .. n - 1] :: [Int]]

  -- make a dummy function that's moderately expensive to evaluate
  putStrLn "creating dummy function...."
  x <- SX.sym "x"
  let y = iterate sin x !! 100000
      f0 = Function.new "f" [x] [y]

  -- evaluate it serially, the old-fasioned way
  xs <- MX.symVec"x" n
  let ys = [C.apply1 f0 [xs ! fromIntegral k] | k <- [0 .. n - 1]]
      fNaiveParallel = Function.new "fParallel" [xs] [C.vcat ys]
  putStrLn "evaluating naive parallel function..."
  timed "naive parallel function" (C.apply1 fNaiveParallel [dummyInput])

  -- evaluate it using new serial map construct
  let fMap = Function.map f0 n
  putStrLn "evaluating serial map function..."
  timed "serial map function" (C.apply1 fMap [dummyInput])

  -- evaluate it using new parallel map construct
  let fPar = Function.mapWith f0 n "openmp"
  putStrLn "evaluating parallel map function..."
  timed "parallel map function" (C.apply1 fPar [dummyInput])
