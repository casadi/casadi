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
-- Demonstration on how the algorithm of an SX function can be accessed and its operations can be transversed.

import qualified Casadi as C
import qualified Casadi.SX as SX
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi (DM, (!))
import Control.Monad (foldM)

main :: IO ()
main = do
  -- Create a function
  a <- SX.sym "a"
  b <- SX.symVec"b" 2
  let f = Function.named "f" [a, b] [2 * a + b] ["a", "b"] ["r"]

  -- Input values of the same dimensions as the above
  let inputVal = [[2], [3, 4]] :: [[Double]]

  -- For debugging
  let instr = Function.instructionsSx f

  -- Loop over the algorithm; work vector and outputs by index
  let step (work, out) k = do
        -- Get the atomic operation
        let op = Function.instructionId f k
            o = Function.instructionOutput f k
            i = Function.instructionInput f k
            w j = work Map.! j
            set v = pure (Map.insert (head o) v work, out)
        case () of
          _ | op == C.opConst -> do
                let v = Function.instructionConstant f k
                putStrLn ("work[ " ++ show (head o) ++ " ] =  " ++ show v)
                set v
            | op == C.opInput -> do
                let v = inputVal !! (i !! 0) !! (i !! 1)
                putStrLn ("work[ " ++ show (head o) ++ " ] = input[ " ++ show (i !! 0) ++ " ][ " ++ show (i !! 1) ++ " ]             --->  " ++ show v)
                set v
            | op == C.opOutput -> do
                let v = w (head i)
                putStrLn ("output[ " ++ show (o !! 0) ++ " ][ " ++ show (o !! 1) ++ " ] = work[ " ++ show (head i) ++ " ]              --->  " ++ show v)
                pure (work, Map.insert (o !! 0, o !! 1) v out)
            | op == C.opTwice -> do
                let v = 2 * w (head i)
                putStrLn ("work[ " ++ show (head o) ++ " ] = 2*work[ " ++ show (head i) ++ " ]                          --->  " ++ show v)
                set v
            | op == C.opAdd -> do
                let v = w (i !! 0) + w (i !! 1)
                putStrLn ("work[ " ++ show (head o) ++ " ] = work[ " ++ show (i !! 0) ++ " ] + work[ " ++ show (i !! 1) ++ " ]         --->  " ++ show v)
                set v
            | op == C.opMul -> do
                let v = w (i !! 0) * w (i !! 1)
                putStrLn ("work[ " ++ show (head o) ++ " ] = work[ " ++ show (i !! 0) ++ " ] * work[ " ++ show (i !! 1) ++ " ]         --->  " ++ show v)
                set v
            | otherwise -> do
                let dispIn = ["work[" ++ show j ++ "]" | j <- i]
                fail ("Unknown operation: " ++ show op ++ " -- " ++ C.printOperator (instr ! fromIntegral k) dispIn)
  (_, outputVal) <- foldM step (Map.empty, Map.empty :: Map.Map (Int, Int) Double) [0 .. Function.nInstructions f - 1]

  putStrLn "------"
  putStrLn ("Evaluated " ++ show f)
  let [expected] = C.apply f (map DM.new inputVal)
  putStrLn ("Expected:  [" ++ show expected ++ "]")
  putStrLn ("Got:       " ++ show [[outputVal Map.! (0, j) | j <- [0, 1]]])
