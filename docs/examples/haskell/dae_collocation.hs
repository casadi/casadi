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
-- @author: Mario Zanon and Sebastien Gross, KU Leuven 2012

import qualified Casadi as C
import qualified Casadi.SX as SX
import qualified Casadi.MX as MX
import qualified Casadi.DM as DM
import qualified Casadi.Function as Function
import qualified Data.Map.Strict as Map
import Casadi (DM, SX, MX, (!), (!.), range, from)
import Data.List (intercalate)
import Text.Printf (printf)

inf :: Double
inf = 1 / 0

-- A block of the NLP variable vector: what it is, its size, initial guess and bounds
data Key = KP | KX Int Int Int | KU Int | KF deriving (Eq, Ord)

data Block = Block {bkey :: Key, binit :: [Double], blb :: [Double], bub :: [Double]}

main :: IO ()
main = do
  -- -----------------------------------------------------------------------------
  -- Collocation setup
  -- -----------------------------------------------------------------------------
  let nicp = 1 :: Int -- Number of (intermediate) collocation points per control interval
      xref = 0.1 -- chariot reference
      l = 1 -- - -> crane, + -> pendulum
      m = 1
      mm = 1
      g = 9.81
      tf = 5
      nk = 50 :: Int
      ndstate = 6
      nastate = 1

  -- Degree of interpolating polynomial
  let deg = 4 :: Int

  -- Radau collocation points
  let cp = "radau"

  -- Size of the finite elements
  let h = tf / fromIntegral nk / fromIntegral nicp :: Double

  -- Collocation point
  tau <- SX.sym "tau"

  -- All collocation time points
  let tauRoot = 0 : C.collocationPointsWith deg cp

  -- For all collocation points: eq 10.4 or 10.17 in Biegler's book
  -- Construct Lagrange polynomials to get the polynomial basis at the collocation point
  let lagr js j = product [(tau - SX.new (tauRoot !! j2)) / SX.new (tauRoot !! j - tauRoot !! j2) | j2 <- js, j2 /= j]
      evalAt :: SX -> Double -> Double
      evalAt e t = DM.toDouble (head (C.apply (Function.new "fcn" [tau] [e]) [DM.new t]))
      -- Evaluate the polynomial at the final time to get the coefficients of the continuity equation
      d = [evalAt (lagr [0 .. deg] j) 1 | j <- [0 .. deg]]
      -- Evaluate the time derivative of the polynomial at all collocation points to get the coefficients of the continuity equation
      c = [[evalAt (C.tangent (lagr [0 .. deg] j) tau) (tauRoot !! j2) | j2 <- [0 .. deg]] | j <- [0 .. deg]]

  -- -----------------------------------------------------------------------------
  -- Model setup
  -- -----------------------------------------------------------------------------

  -- Declare variables (use scalar graph)
  tt <- SX.sym "t" -- time
  u <- SX.sym "u" -- control
  xa <- SX.symVec"xa" nastate -- algebraic state
  xddot <- SX.symVec"xdot" ndstate -- differential state time derivative
  p <- SX.symVec"p" 0 -- parameters
  [x, y, w, dx, dy, dw] <- mapM SX.sym ["x", "y", "w", "dx", "dy", "dw"]
  let xd = C.vcat [x, y, w, dx, dy, dw] :: SX -- differential state

  let res = C.vcat
        [ xddot ! 0 - dx
        , xddot ! 1 - dy
        , xddot ! 2 - dw
        , m * xddot ! 3 + (x - w) * xa
        , m * xddot ! 4 + y * xa - g * m
        , mm * xddot ! 5 + (w - x) * xa + u
        , (x - w) * (xddot ! 3 - xddot ! 5) + y * xddot ! 4 + dy * dy + (dx - dw) * (dx - dw)
        ] :: SX

  -- System dynamics (implicit formulation)
  let ffcn = Function.new "ffcn" [tt, xddot, xd, xa, u, p] [res]

  -- Objective function
  let mayerTerm = Function.new "mayer" [tt, xd, xa, u, p] [(x - xref) * (x - xref) + (w - xref) * (w - xref) + dx * dx + dy * dy]
      lagrangeTerm = Function.new "lagrange" [tt, xd, xa, u, p] [(x - xref) * (x - xref) + (w - xref) * (w - xref)]

  -- Control bounds and initial guess (for every time interval, even though it stays constant)
  let uMin = [-2]
      uMax = [2]
      uInit = [0]

  -- Differential state bounds: path, initial, final; initial guess
  let xdMin = replicate 6 (-inf)
      xdMax = replicate 6 inf
      xdiMin = [0, l, 0, 0, 0, 0]
      xdiMax = [0, l, 0, 0, 0, 0]
      xdfMin = replicate 6 (-inf)
      xdfMax = replicate 6 inf
      xdInit = [0, l, 0, 0, 0, 0]

  -- Algebraic state bounds and initial guess
  let xaMin = [-inf]
      xaMax = [inf]
      xaInit = [signum l * 9.81]

  -- Parameter bounds and initial guess
  let pMin = []
      pMax = []
      pInit = []

  -- -----------------------------------------------------------------------------
  -- Constraints setup
  -- -----------------------------------------------------------------------------

  -- Initial, path and final constraints (none)
  let noCon name = Function.new name [tt, xd, xa, u, p] [SX.def]
      icfcn = noCon "icfcn"
      pcfcn = noCon "pcfcn"
      fcfcn = noCon "fcfcn"

  -- -----------------------------------------------------------------------------
  -- NLP setup
  -- -----------------------------------------------------------------------------

  -- Dimensions of the problem
  let ndiff = SX.nnz xd -- number of differential states
      nalg = SX.nnz xa -- number of algebraic states
      nu = SX.nnz u -- number of controls
      np = SX.nnz p -- number of parameters

  -- All variables with bounds and initial guess, in order
  let blocks =
        [Block KP pInit pMin pMax]
          ++ concat
            [ [ if k == 0 && i == 0 && j == 0
                  then Block (KX k i j) xdInit xdiMin xdiMax
                  else if j /= 0
                    then Block (KX k i j) (xdInit ++ xaInit) (xdMin ++ xaMin) (xdMax ++ xaMax)
                    else Block (KX k i j) xdInit xdMin xdMax
              | i <- [0 .. nicp - 1], j <- [0 .. deg] ]
                ++ [Block (KU k) uInit uMin uMax]
            | k <- [0 .. nk - 1] ]
          ++ [Block KF xdInit xdfMin xdfMax]
      offsets = Map.fromList (zip (map bkey blocks) (scanl (+) 0 (map (length . binit) blocks)))
      nv = sum (map (length . binit) blocks)

  -- NLP variable vector
  v <- MX.symVec"V" nv
  let part key a b = v ! range (offsets Map.! key + a) (offsets Map.! key + b)
      pp = part KP 0 np
      -- Collocated states and parametrized control
      xdv k i j = if k == nk then part KF 0 ndiff else part (KX k i j) 0 ndiff
      xav k i j = part (KX k i j) ndiff (ndiff + nalg)
      uv k = part (KU k) 0 nu
      call f args = head (C.apply f (0 : args)) :: MX

  -- Constraint function for the NLP, with bounds
  let ick = call icfcn [xdv 0 0 0, xav 0 0 1, uv 0, pp]
      element k i =
        concat
          [ let -- Get an expression for the state derivative at the collocation point
                xpJk = sum [MX.new (c !! j2 !! j) * xdv k i j2 | j2 <- [0 .. deg]]
                -- Add collocation equations to the NLP
                fk = call ffcn [xpJk / MX.new h, xdv k i j, xav k i j, uv k, pp]
                -- Evaluate the path constraint function
                pck = call pcfcn [xdv k i j, xav k i j, uv k, pp]
            in [ (fk ! range 0 ndiff, replicate ndiff 0) -- impose system dynamics (for the differential states (eq 10.19b))
               , (fk ! from ndiff, replicate nalg 0) -- impose system dynamics (for the algebraic states (eq 10.19b))
               , (pck, [])
               ]
          | j <- [1 .. deg] ]
          ++
          -- Add continuity equation to NLP
          let xfK = sum [MX.new (d !! j) * xdv k i j | j <- [0 .. deg]]
              next = if i == nicp - 1 then xdv (k + 1) 0 0 else xdv k (i + 1) 0
          in [(next - xfK, replicate ndiff 0)]
      (kl, il, jl) = (nk - 1, nicp - 1, deg)
      fck = call fcfcn [xdv kl il jl, xav kl il jl, uv kl, pp]
      cons = [(ick, [])] ++ concat [element k i | k <- [0 .. nk - 1], i <- [0 .. nicp - 1]] ++ [(fck, [])]
      gv = map fst cons
      lbg = concatMap snd cons
      ubg = lbg

  -- Objective function of the NLP: Mayer term
  let objMayer = call mayerTerm [xdv kl il jl, xav kl il jl, uv kl, pp]

  -- Lagrange term
  let lDotAtTauRoot = DM.t (DM.new c)
      lAtOne = DM.new d
      ldInv = C.inv (lDotAtTauRoot !. (from 1, from 1)) :: DM
      lagrange = sum
        [ let terms = [call lagrangeTerm [xdv k i j, xav k i j, uv k, pp] | j <- [1 .. deg]]
              dqs = MX.new h * C.vvcat terms
              qs = C.mtimes ldInv dqs :: MX
          in C.mtimes (MX.t qs) (lAtOne ! from 1) :: MX
        | k <- [0 .. nk - 1], i <- [0 .. nicp - 1] ]
      objTotal = objMayer + lagrange

  -- NLP
  let nlp = Map.fromList [("x", v), ("f", objTotal), ("g", C.vcat gv)]

  -- ----
  -- SOLVE THE NLP
  -- ----

  -- NLP solver options
  let opts = Map.fromList
        [ ("expand", C.toValue True)
        , ("ipopt.max_iter", C.toValue (1000 :: Int))
        , ("ipopt.tol", C.toValue (1e-4 :: Double))
        , ("ipopt.linear_solver", C.toValue "ma27")
        ]

  -- Allocate an NLP solver
  let solver = C.nlpsolWith "solver" "ipopt" nlp opts

  -- Solve the problem
  sol <- C.orThrow $ Function.call solver $ Map.fromList
    [ ("x0", DM.new (concatMap binit blocks)) -- Initial condition
    , ("lbx", DM.new (concatMap blb blocks)) -- Bounds on x
    , ("ubx", DM.new (concatMap bub blocks))
    , ("lbg", DM.new lbg) -- Bounds on g
    , ("ubg", DM.new ubg)
    ]

  -- Print the optimal cost
  putStrLn ("optimal cost:  " ++ show (DM.toDouble (sol Map.! "f")))

  -- Retrieve the solution
  let vOpt = DM.nonzeros (sol Map.! "x")

  -- ----
  -- RETRIEVE THE SOLUTION
  -- ----
  let at key a = vOpt !! (offsets Map.! key + a)
      points = [(k, i, j) | k <- [0 .. nk - 1], i <- [0 .. nicp - 1], j <- [0 .. deg]]
      xdOpt r = [at (KX k i j) r | (k, i, j) <- points] ++ [at KF r]
      xaOpt r k i = [at (KX k i j) (ndiff + r) | j <- [1 .. deg]]
      uOpt r = concat [replicate ((deg + 1) * nicp) (at (KU k) r) | k <- [0 .. nk - 1]] ++ [0]

  -- The algebraic states are not defined at the first collocation point of the finite elements:
  -- with the polynomials we compute them at that point
  let da = [evalAt (lagr [1 .. deg] j) (head tauRoot) | j <- [1 .. deg]]
      xaPlt r =
        let vals = concat [sum (zipWith (*) da (xaOpt r k i)) : xaOpt r k i | k <- [0 .. nk - 1], i <- [0 .. nicp - 1]]
        in vals ++ [last vals]

  let tg = map (* h) tauRoot
      tgrid0 = concat [map (+ (h * fromIntegral k)) tg | k <- [0 .. nk * nicp - 1]]
      tgrid = tgrid0 ++ [last tgrid0]

  -- Print the results
  let every vs = intercalate ", " [printf "%.6f" x' | (n, x') <- zip [0 :: Int ..] vs, n `mod` (deg + 1) == 0]
  putStrLn ("t:      [" ++ every tgrid ++ "]")
  putStrLn ("x:      [" ++ every (xdOpt 0) ++ "]")
  putStrLn ("y:      [" ++ every (xdOpt 1) ++ "]")
  putStrLn ("w:      [" ++ every (xdOpt 2) ++ "]")
  putStrLn ("u:      [" ++ every (uOpt 0) ++ "]")
  putStrLn ("lambda: [" ++ every (xaPlt 0) ++ "]")
