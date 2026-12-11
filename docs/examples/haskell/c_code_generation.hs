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
import Casadi (DM, SX)
import Control.Exception (evaluate)
import Control.Monad (forM_, when)
import Data.Time.Clock (diffUTCTime, getCurrentTime)
import System.Environment (getArgs)
import System.Process (callCommand)

-- Seconds taken by an action
timed :: IO () -> IO Double
timed act = do
  t1 <- getCurrentTime
  act
  t2 <- getCurrentTime
  pure (realToFrac (diffUTCTime t2 t1))

main :: IO ()
main = do
  args <- getArgs
  -- Flag wether compiling should take place or not
  let compileme = take 1 args /= ["nc"]
  when compileme $ putStrLn "Info: Use 'c_code_generation nc' to omit compiling"

  -- Form an expression for the gradient of the determinant
  x <- SX.symMat"x" 7 7
  let gd = C.gradient (C.det x :: SX) x :: SX

  -- Random point to evaluate it
  x0 <- DM.randWith 7 7

  -- Form a function and generate C code
  let name = "grad_det"
      gradDet = Function.named name [x] [gd] ["x"] ["gd"]
  cname <- Function.generate gradDet

  let compile flags oname = do
        putStrLn ("Compiling " ++ flags ++ ":  " ++ oname)
        dt <- timed (when compileme (callCommand ("gcc -fPIC -shared " ++ flags ++ " " ++ cname ++ " -o " ++ oname)))
        putStrLn ("time =  " ++ show (dt * 1e3) ++ "  ms")
      onameNoOpt = name ++ "_no_opt.so"
      onameO3 = name ++ "_O3.so"
      onameOs = name ++ "_Os.so"
  compile "" onameNoOpt
  compile "-O3" onameO3
  compile "-Os" onameOs

  -- Read function
  let fTest = gradDet : [C.external name ("./" ++ o) | o <- [onameNoOpt, onameO3, onameOs]]
  forM_ fTest $ \f -> do
    let nrep = 10000 :: Int
    -- A pure call is evaluated once per value: each repetition gets its own expression
    dt <- timed (forM_ [1 .. nrep] (\_ -> evaluate (Function.call f [x0]) >> pure ()))
    let [r] = C.apply f [x0]
        dtRep = dt / fromIntegral nrep
        numOp = Function.nNodes gradDet
    putStrLn ("result =  " ++ show (DM.nonzeros r))
    putStrLn ("time =  " ++ show (dtRep * 1e3) ++ "  ms")
    putStrLn ("number of elementary operations:  " ++ show numOp)
    putStrLn ("time per elementary operations:  " ++ show (dtRep / fromIntegral numOp * 1e9) ++ "  ns")
