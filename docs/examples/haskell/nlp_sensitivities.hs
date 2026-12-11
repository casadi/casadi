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
--
-- Direct-collocation Van der Pol OCP solved with an SQP method (qrqp QP
-- sub-solver) for accurate multipliers, then NLP-solution sensitivities w.r.t.
-- a perturbation parameter P: Hessian via factory, forward AD vs finite
-- differences, and reverse AD.

import qualified Casadi as C
import qualified Casadi.SX as SX
import qualified Casadi.MX as MX
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi (DM, MX, (!.), (*^), all_)
import Control.Monad (foldM, forM, forM_)

inf :: Double
inf = 1 / 0

-- Polynomials with coefficients in decreasing powers, like numpy's poly1d
polyMul :: [Double] -> [Double] -> [Double]
polyMul a b = [sum [a !! i * b !! (k - i) | i <- [0 .. k], i < length a, k - i < length b] | k <- [0 .. length a + length b - 2]]

polyEval :: [Double] -> Double -> Double
polyEval p x = foldl (\acc c -> acc * x + c) 0 p

polyDer :: [Double] -> [Double]
polyDer p = zipWith (*) (init p) (map fromIntegral [length p - 1, length p - 2 .. 1 :: Int])

polyInt :: [Double] -> [Double]
polyInt p = zipWith (/) p (map fromIntegral [length p, length p - 1 .. 1 :: Int]) ++ [0]

-- One control interval: its variables, bounds, guesses, constraints and cost
data Interval = Interval {vars :: [MX], lbw, ubw, w0 :: [Double], gs :: [MX], cost :: MX, uk, xEnd :: MX}

main :: IO ()
main = do
  -- Degree of interpolating polynomial
  let d = 3

  -- Get collocation points
  let tauRoot = 0 : C.collocationPointsWith d "legendre"

  -- Lagrange polynomials of the basis, one per collocation point
  let basis j = foldl polyMul [1] [[1 / s, -(tauRoot !! r) / s] | r <- [0 .. d], r /= j, let s = tauRoot !! j - tauRoot !! r]
      -- Coefficients of the collocation equation
      c = [[polyEval (polyDer (basis j)) (tauRoot !! r) | r <- [0 .. d]] | j <- [0 .. d]]
      -- Coefficients of the continuity equation
      dd = [polyEval (basis j) 1 | j <- [0 .. d]]
      -- Coefficients of the quadrature function
      b = [polyEval (polyInt (basis j)) 1 | j <- [0 .. d]]

  -- Time horizon
  let tf = 10

  -- Declare model variables
  x1 <- SX.sym "x1"
  x2 <- SX.sym "x2"
  u <- SX.sym "u"
  let x = C.vcat [x1, x2]

  -- Model equations
  let xdot = C.vcat [(1 - x2 ** 2) * x1 - x2 + u, x1]

  -- Objective term
  let l = x1 ** 2 + x2 ** 2 + u ** 2

  -- Continuous time dynamics
  let f = Function.named "f" [x, u] [xdot, l] ["x", "u"] ["xdot", "L"]

  -- Control discretization
  let n = 20 :: Int -- number of control intervals
      h = tf / fromIntegral n

  -- "Lift" initial conditions
  x0 <- MX.symVec"X0" 2

  -- Perturb with P
  p <- MX.symVec"P" 2

  -- Formulate the NLP
  let interval xk k = do
        -- New NLP variable for the control
        ukk <- MX.sym ("U_" ++ show k)
        -- State at collocation points
        xc <- forM [0 .. d - 1] $ \j -> MX.symVec ("X_" ++ show k ++ "_" ++ show j) 2
        -- Collocation equations and quadrature contributions
        let colloc j =
              let xp = (c !! 0 !! j) *^ xk + sum [(c !! (r + 1) !! j) *^ (xc !! r) | r <- [0 .. d - 1]]
                  [fj, qj] = C.apply f [xc !! (j - 1), ukk]
              in (h *^ fj - xp, (b !! j * h) *^ qj)
            (eqs, qs) = unzip (map colloc [1 .. d])
            xkEnd = (dd !! 0) *^ xk + sum [(dd !! j) *^ (xc !! (j - 1)) | j <- [1 .. d]]
        -- New NLP variable for state at end of interval
        xNext <- MX.symVec ("X_" ++ show (k + 1)) 2
        pure (xNext, Interval
          { vars = ukk : xc ++ [xNext]
          , lbw = -1 : concat (replicate (d + 1) [-0.25, -inf])
          , ubw = 0.85 : concat (replicate (d + 1) [inf, inf])
          , w0 = 0 : concat (replicate (d + 1) [0, 0])
          , gs = eqs ++ [xkEnd - xNext] -- equality constraints
          , cost = sum qs
          , uk = ukk
          , xEnd = xNext })
      step (xk, ivs) k = do
        (xNext, iv) <- interval xk k
        pure (xNext, ivs ++ [iv])
  (_, ivs) <- foldM step (x0 + p, []) [0 .. n - 1]

  -- Concatenate vectors
  let w = C.vcat (x0 : concatMap vars ivs) :: MX
      g = C.vcat (concatMap gs ivs) :: MX
      xPlot = C.hcat (x0 : map xEnd ivs) :: MX
      uPlot = C.hcat (map uk ivs) :: MX
      jj = sum (map cost ivs)
      ng = 2 * length (concatMap gs ivs)
      w0v = DM.new ([0, 1] ++ concatMap w0 ivs)
      lbwv = DM.new ([0, 1] ++ concatMap lbw ivs)
      ubwv = DM.new ([0, 1] ++ concatMap ubw ivs)
      lbgv = DM.new (replicate ng (0 :: Double))
      ubgv = DM.new (replicate ng (0 :: Double))

  -- Create an NLP solver
  let prob = Map.fromList [("f", jj), ("x", w), ("g", g), ("p", p)]

  -- Function to get x and u trajectories from w
  let trajectories = Function.named "trajectories" [w] [xPlot, uPlot] ["w"] ["x", "u"]

  -- Create an NLP solver, using SQP and active-set QP for accurate multipliers
  let opts = Map.fromList
        [ ("qpsol", C.toValue "qrqp")
        , ("qpsol_options", C.toValue (Map.fromList [("print_iter", False), ("error_on_fail", False)]))
        , ("print_time", C.toValue False) ]
      solver = C.nlpsolWith "solver" "sqpmethod" prob opts

  -- Solve the NLP
  sol <- C.orThrow $ Function.call solver $ Map.fromList
    [("x0", w0v), ("lbx", lbwv), ("ubx", ubwv), ("lbg", lbgv), ("ubg", ubgv), ("p", 0)]
  let s k = sol Map.! k :: DM

  -- Extract trajectories
  let [xOpt, uOpt] = C.apply trajectories [s "x"]

  -- Plot the result (printed instead)
  putStrLn ("x1: " ++ show (xOpt !. (0, all_)))
  putStrLn ("x2: " ++ show (xOpt !. (1, all_)))
  putStrLn ("u: " ++ show uOpt)

  -- High-level approach:
  -- Use factory to e.g. to calculate Hessian of optimal f w.r.t. p
  let hsolver = Function.factory solver "h" (Function.nameIn solver) ["hess:f:p:p"]
  putStrLn "hsolver generated"
  hsol <- C.orThrow $ Function.call hsolver $ Map.fromList
    [ ("x0", s "x"), ("lam_x0", s "lam_x"), ("lam_g0", s "lam_g")
    , ("lbx", lbwv), ("ubx", ubwv), ("lbg", lbgv), ("ubg", ubgv), ("p", 0) ]
  putStrLn "Hessian of f w.r.t. p:"
  print (hsol Map.! "hess_f_p_p" :: DM)

  -- Low-level approach: Calculate directional derivatives.
  -- We will calculate two directions simultaneously
  let nfwd = 2

  -- Forward mode AD for the NLP solver object
  let fwdSolver = Function.forward solver nfwd
  putStrLn "fwd_solver generated"

  -- Seeds, initalized to zero
  let zerosLike v = replicate nfwd (DM.zerosSparsity (DM.sparsity v))
      fwdLbx = zerosLike (s "x")
      fwdUbx = zerosLike (s "x")
      fwdLbg = zerosLike (s "g")
      fwdUbg = zerosLike (s "g")
      -- Let's preturb P: the first nonzero of P in direction 0, the second in direction 1
      fwdP = [C.modify (DM.zerosSparsity (MX.sparsity p)) (\m -> C.writeAt m (fromIntegral k) 1) | k <- [0 .. nfwd - 1]]

  -- Calculate sensitivities using AD
  solFwd <- C.orThrow $ Function.call fwdSolver $ Map.fromList
    [ ("out_x", s "x"), ("out_lam_g", s "lam_g"), ("out_lam_x", s "lam_x"), ("out_f", s "f"), ("out_g", s "g")
    , ("lbx", lbwv), ("ubx", ubwv), ("lbg", lbgv), ("ubg", ubgv)
    , ("fwd_lbx", C.hcat fwdLbx), ("fwd_ubx", C.hcat fwdUbx), ("fwd_lbg", C.hcat fwdLbg), ("fwd_ubg", C.hcat fwdUbg)
    , ("p", 0), ("fwd_p", C.hcat fwdP) ]

  -- Calculate the same thing using finite differences
  let hh = 1e-3
      perturbed sgn k = C.orThrow $ Function.call solver $ Map.fromList
        [ ("x0", s "x"), ("lam_g0", s "lam_g"), ("lam_x0", s "lam_x")
        , ("lbx", lbwv + (sgn * hh) *^ (fwdLbx !! k + fwdUbx !! k))
        , ("ubx", ubwv + (sgn * hh) *^ (fwdLbx !! k + fwdUbx !! k))
        , ("lbg", lbgv + (sgn * hh) *^ (fwdLbg !! k + fwdUbg !! k))
        , ("ubg", ubgv + (sgn * hh) *^ (fwdLbg !! k + fwdUbg !! k))
        , ("p", 0 + (sgn * hh) *^ (fwdP !! k)) ]
  pert <- forM [0 .. nfwd - 1] (perturbed 1)

  -- Print the result
  forM_ ["f"] $ \key -> do
    putStrLn "=========="
    putStrLn ("Checking " ++ key)
    putStrLn "finite differences"
    forM_ pert $ \pk -> print ((pk Map.! key - s key) / DM.new hh)
    putStrLn "AD fwd"
    let m = solFwd Map.! ("fwd_" ++ key) :: DM
    forM_ [0 .. nfwd - 1] $ \k -> print (m !. (all_, fromIntegral k))

  -- Perturb again, in the opposite direction for second order derivatives
  pert2 <- forM [0 .. nfwd - 1] (perturbed (-1))

  -- Print the result
  forM_ ["f"] $ \key -> do
    putStrLn ("finite differences, second order: " ++ key)
    forM_ (zip pert pert2) $ \(pk, pk2) -> print ((pk Map.! key - 2 * s key + pk2 Map.! key) / DM.new (hh * hh))

  -- Reverse mode AD for the NLP solver object
  let nadj = 1
      adjSolver = Function.reverse solver nadj
  putStrLn "adj_solver generated"

  -- Seeds, initalized to zero
  let adjF = replicate nadj (C.modify (DM.zerosSparsity (DM.sparsity (s "f"))) (\m -> C.writeAt m 0 1)) -- Study which inputs influence f
      adjG = replicate nadj (DM.zerosSparsity (DM.sparsity (s "g")))
      adjX = replicate nadj (DM.zerosSparsity (DM.sparsity (s "x")))

  -- Calculate sensitivities using AD
  solAdj <- C.orThrow $ Function.call adjSolver $ Map.fromList
    [ ("out_x", s "x"), ("out_lam_g", s "lam_g"), ("out_lam_x", s "lam_x"), ("out_f", s "f"), ("out_g", s "g")
    , ("lbx", lbwv), ("ubx", ubwv), ("lbg", lbgv), ("ubg", ubgv)
    , ("adj_f", C.hcat adjF), ("adj_g", C.hcat adjG), ("p", 0), ("adj_x", C.hcat adjX) ]

  -- Print the result
  forM_ ["p"] $ \key -> do
    putStrLn "=========="
    putStrLn ("Checking " ++ key)
    putStrLn "Reverse mode AD"
    print (solAdj Map.! ("adj_" ++ key) :: DM)
