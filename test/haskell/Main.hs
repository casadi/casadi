-- | Runs the Haskell tests: Main [substring...] runs the tests whose name contains one
module Main (main) where

import CasadiTest
import qualified DaeBuilderTest
import qualified IntegrationTest
import qualified ConicTest
import qualified NlpTest
import qualified ADTest
import qualified OptistackTest
import qualified FunctionTest
import qualified MXTest
import qualified MatrixTest
import qualified SXTest
import qualified SparsityTest
import qualified TypemapsTest

main :: IO ()
main = runTests (concat [SparsityTest.tests, MatrixTest.tests, SXTest.tests, MXTest.tests, TypemapsTest.tests, FunctionTest.tests, ADTest.tests, OptistackTest.tests, ConicTest.tests, NlpTest.tests, IntegrationTest.tests, DaeBuilderTest.tests])
