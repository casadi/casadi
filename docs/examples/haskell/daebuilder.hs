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
-- Example on how to use the DaeBuilder class
-- Joel Andersson, UW Madison 2017

import qualified Casadi.DaeBuilder as DaeBuilder

main :: IO ()
main = do
  -- Start with an empty DaeBuilder instance
  dae <- DaeBuilder.new "rocket"

  -- Add input expressions
  a <- DaeBuilder.addVar dae "a" "parameter" "tunable"
  b <- DaeBuilder.addVar dae "b" "parameter" "tunable"
  u <- DaeBuilder.addCausality dae "u" "input"
  h <- DaeBuilder.add dae "h"
  v <- DaeBuilder.add dae "v"
  m <- DaeBuilder.add dae "m"

  -- Constants
  let g = 9.81 -- gravity

  -- Set ODE right-hand-side
  hdot <- DaeBuilder.derWith dae h
  vdot <- DaeBuilder.derWith dae v
  mdot <- DaeBuilder.derWith dae m
  DaeBuilder.eq dae hdot v
  DaeBuilder.eq dae vdot ((u - a * v ** 2) / m - g)
  DaeBuilder.eq dae mdot (-b * u ** 2)

  -- Specify initial conditions
  DaeBuilder.setStart dae "h" (0 :: Double)
  DaeBuilder.setStart dae "v" (0 :: Double)
  DaeBuilder.setStart dae "m" (1 :: Double)

  -- Add meta information
  DaeBuilder.setUnit dae "h" "m"
  DaeBuilder.setUnit dae "v" "m/s"
  DaeBuilder.setUnit dae "m" "kg"

  -- Print DAE
  DaeBuilder.dispWith dae True
