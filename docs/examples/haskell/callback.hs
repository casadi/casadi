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
-- How to use Callback
-- Joel Andersson

import qualified Casadi as C
import qualified Casadi.Callback as Callback
import qualified Casadi.Callback.Impl as Impl
import qualified Casadi.DM as DM
import qualified Casadi.MX as MX
import qualified Casadi.Function as Function
import qualified Casadi.Sparsity as Sparsity
import qualified Data.Map.Strict as Map
import Casadi (DM, MX, Value, (!.))
import Data.IORef

-- A callback computing sin(d*x); its state is the closure
myCallback :: String -> Double -> Map.Map String Value -> IO Callback.Callback
myCallback name d opts = do
  cb <- Impl.fromImpl Impl.defImpl
    { Impl.getNIn = Just (pure 1)
    , Impl.getNOut = Just (pure 1)
    , Impl.init = Just (putStrLn "initializing object")
    , Impl.eval = Just (\[x] -> pure [sin (DM.new d * x)])
    }
  Callback.constructWith cb name opts
  pure cb

-- Derivates OPTION 2-4: a 4-by-3 example, with forward, reverse or Jacobian information
-- Example from https://www.youtube.com/watch?v=mYOkLkS5yqc&t=4s
split4 :: DM -> (DM, DM, DM, DM)
split4 x = case C.vertsplit x of
  [a, b, c, d] -> (a, b, c, d)
  _ -> error "split4: four entries expected"

exampleEval :: [DM] -> [DM]
exampleEval arg = [C.vcat [sin c * d + d ** 2, 2 * a + c, b ** 2 + 5 * c]]
  where (a, b, c, d) = split4 (head arg)

-- Shared by the Example4To3 variants, like the Python base class
example4To3 :: Impl.CallbackImpl
example4To3 = Impl.defImpl
  { Impl.getNIn = Just (pure 1)
  , Impl.getNOut = Just (pure 1)
  , Impl.getSparsityIn = Just (\_ -> pure (Sparsity.denseWith 4 1))
  , Impl.getSparsityOut = Just (\_ -> pure (Sparsity.denseWith 3 1))
  , Impl.eval = Just (pure . exampleEval)
  }

forwardFun :: Impl.CallbackImpl
forwardFun = Impl.defImpl
  { Impl.getNIn = Just (pure 3)
  , Impl.getNOut = Just (pure 1)
  , Impl.getSparsityIn = Just $ \i -> pure $ case i of
      0 -> Sparsity.denseWith 4 1 -- nominal input
      1 -> Sparsity.new 3 1 -- nominal output
      _ -> Sparsity.denseWith 4 1 -- Forward seed
  , Impl.getSparsityOut = Just (\_ -> pure (Sparsity.denseWith 3 1)) -- Forward sensitivity
  , Impl.eval = Just $ \arg -> do
      let (a, b, c, d) = split4 (arg !! 0)
          (aDot, bDot, cDot, dDot) = split4 (arg !! 2)
      putStrLn ("Forward sweep with " ++ unwords (map show [aDot, bDot, cDot, dDot]))
      let w0 = sin c
          w0Dot = cos c * cDot
          w1Dot = w0Dot * d + w0 * dDot
          w2Dot = 2 * dDot * d
          r0Dot = w1Dot + w2Dot
          w3Dot = 2 * aDot
          r1Dot = w3Dot + cDot
          w4Dot = 2 * bDot * b
          w5Dot = 5 * w0Dot
          r2Dot = w4Dot + w5Dot
      pure [C.vcat [r0Dot, r1Dot, r2Dot]]
  }

reverseFun :: Impl.CallbackImpl
reverseFun = Impl.defImpl
  { Impl.getNIn = Just (pure 3)
  , Impl.getNOut = Just (pure 1)
  , Impl.getSparsityIn = Just $ \i -> pure $ case i of
      0 -> Sparsity.denseWith 4 1 -- nominal input
      1 -> Sparsity.new 3 1 -- nominal output
      _ -> Sparsity.denseWith 3 1 -- Reverse seed
  , Impl.getSparsityOut = Just (\_ -> pure (Sparsity.denseWith 4 1)) -- Reverse sensitivity
  , Impl.eval = Just $ \arg -> do
      let (_, b, c, d) = split4 (arg !! 0)
          [r0Bar, r1Bar, r2Bar] = C.vertsplit (arg !! 2)
      putStrLn ("Reverse sweep with " ++ unwords (map show [r0Bar, r1Bar, r2Bar]))
      let w0 = sin c
          w0Bar = 5 * r2Bar + r0Bar * d
          bBar = 2 * b * r2Bar
          aBar = 2 * r1Bar
          dBar = 2 * d * r0Bar + w0 * r0Bar
          cBar = r1Bar + cos c * w0Bar
      pure [C.vcat [aBar, bBar, cBar, dBar]]
  }

jacFun :: Impl.CallbackImpl
jacFun = Impl.defImpl
  { Impl.getNIn = Just (pure 2)
  , Impl.getNOut = Just (pure 1)
  , Impl.getSparsityIn = Just $ \i -> pure $ case i of
      0 -> Sparsity.denseWith 4 1 -- nominal input
      _ -> Sparsity.new 3 1 -- nominal output
  , Impl.getSparsityOut = Just $ \_ ->
      pure (DM.sparsity (C.sparsify (DM.new [[0, 0, 1, 1], [1, 0, 1, 0], [0, 1, 1, 0 :: Double]])))
  , Impl.eval = Just $ \arg -> do
      let (_, b, c, d) = split4 (head arg)
      pure [C.modify (DM.newWith 3 4) $ \r -> do
              C.writeAt2 r 0 2 (d * cos c)
              C.writeAt2 r 0 3 (sin c + 2 * d)
              C.writeAt2 r 1 0 2
              C.writeAt2 r 1 2 1
              C.writeAt2 r 2 1 (2 * b)
              C.writeAt2 r 2 2 5]
  }

-- A derivative callback is kept alive with the callback that created it
withDerivative :: Impl.CallbackImpl -> IO (String -> Map.Map String Value -> IO Function.Function, IORef [Callback.Callback])
withDerivative impl = do
  keep <- newIORef []
  let make name opts = do
        cb <- Impl.fromImpl impl
        Callback.constructWith cb name opts
        modifyIORef keep (cb :)
        pure (Callback.asFunction cb)
  pure (make, keep)

jacobianAt :: Callback.Callback -> IO DM
jacobianAt f = do
  x <- MX.symVec"x" 4
  let [fx] = C.apply f [x]
      j = Function.new "J" [x] [C.jacobian fx x]
  pure (head (C.apply j [DM.new [1, 2, 0, 3 :: Double]]))

main :: IO ()
main = do
  -- Use the function
  f <- myCallback "f" 0.5 Map.empty
  let [res] = C.apply f [2 :: DM]
  print res

  -- You may call the Callback symbolically
  x <- MX.sym "x"
  print (C.apply f [x])

  -- Derivates OPTION 1: finite-differences
  let eps = 1e-5
      [f2] = C.apply f [2 + eps :: DM]
  print ((f2 - res) / eps)

  fd <- myCallback "f" 0.5 (Map.fromList [("enable_fd", C.toValue True)])
  let [fdx] = C.apply fd [x]
      j = Function.new "J" [x] [C.jacobian fdx x]
  print (C.apply j [2 :: DM])

  -- Derivates OPTION 2: Supply forward mode
  (mkFwd, _keepFwd) <- withDerivative forwardFun
  fwd <- Impl.fromImpl example4To3
    { Impl.hasForward = Just (\nfwd -> pure (nfwd == 1))
    , Impl.getForward = Just (\_ name _ _ opts -> mkFwd name opts)
    }
  Callback.construct fwd "f"
  jacobianAt fwd >>= print

  -- Derivates OPTION 3: Supply reverse mode
  (mkRev, _keepRev) <- withDerivative reverseFun
  rev <- Impl.fromImpl example4To3
    { Impl.hasReverse = Just (\nadj -> pure (nadj == 1))
    , Impl.getReverse = Just (\_ name _ _ opts -> mkRev name opts)
    }
  Callback.construct rev "f"
  jacobianAt rev >>= print

  -- Derivates OPTION 4: Supply full Jacobian
  (mkJac, _keepJac) <- withDerivative jacFun
  jac <- Impl.fromImpl example4To3
    { Impl.hasJacobian = Just (pure True)
    , Impl.getJacobian = Just (\name _ _ opts -> mkJac name opts)
    }
  Callback.construct jac "f"
  jacobianAt jac >>= print
