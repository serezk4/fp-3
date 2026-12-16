module Main (main) where

import Control.Monad (forM_, zipWithM_, (>=>))
import Interpolation
import System.Exit (ExitCode (ExitSuccess))
import System.IO (hClose, hFlush, hGetLine, hPutStrLn)
import System.Process
import System.Timeout (timeout)
import Test.Hspec
import Test.QuickCheck (Gen, choose, chooseInt, forAll, vectorOf)
import Text.Read (readMaybe)

main :: IO ()
main = hspec $ do
  describe "Input and arguments" $ do
    it "reads negative fractions, spaces, tabs and semicolons and skips blank lines" $
      run linearArgs " \n-1.5 ; -2.5\n-0.5\t0.5\n\n0.5 2.5\n"
        `shouldReturn` ["linear: -1.5 -2.5", "linear: -0.5 0.5", "linear: 0.5 2.5"]
    it "rejects malformed or non-finite points" $
      mapM_ (reject linearArgs) ["abc", "1", "1 2 3", "1;;2", "NaN 1", "1 Infinity", "1e999 0"]
    it "rejects repeated and decreasing x" $
      mapM_ (fixture >=> reject linearArgs) ["invalid", "err"]
    it "requires a method, a positive finite step and a valid window size" $
      forM_ invalidArgs $
        \args -> reject args ""
    it "checks the spacing after each shift only for finite differences" $ do
      let input = "0 0\n1 1\n2 4\n4 16\n"
      reject ["--finite", "-n", "3", "--step", "1"] input
      run ["--newton", "-n", "3", "--step", "1"] input
        `shouldReturn` ["newton: 0 0", "newton: 1 1", "newton: 2 4", "newton: 3 9", "newton: 4 16"]
    it "tolerates rounding in the spacing of decimal nodes" $
      run ["--finite", "-n", "3", "--step", "0.1"] "0.1 1\n0.2 2\n0.3 3\n"
        `shouldReturn` ["finite: 0.1 1", "finite: 0.2 2", "finite: 0.3 3"]
  describe "Variant 7" $ do
    it "reproduces y = 2x + 1 in every window" $ do
      rows <- fixture "linear" >>= run (allArgs "4" "0.5")
      forM_ methods $ \m ->
        checkPoints rows m [(x, 2 * x + 1) | x <- [-5, -4.5 .. 5]]
    it "distinguishes a chord from the cubic at 1.5" $ do
      rows <- fixture "poly_data" >>= run (allArgs "4" "0.5")
      checkAt rows "linear" 1.5 4.5
      forM_ polynomials $ \m -> checkAt rows m 1.5 3.375
    it "matches the seven-node calculation at 2" $ do
      rows <- fixture "exp_data" >>= run (allArgs "7" "2")
      forM_ polynomials $ \m -> checkAt rows m 2 5.442615455
  describe "Streaming" $ do
    it "produces nothing for empty or incomplete windows" $ do
      run (allArgs "4" "1") "" `shouldReturn` []
      run (allArgs "4" "1") "0 0\n" `shouldReturn` []
      run (allArgs "4" "1") "0 0\n1 1\n" `shouldReturn` ["linear: 0 0", "linear: 1 1"]
    it "keeps one grid across windows without appending an off-grid endpoint" $ do
      rows <- run (allArgs "3" "0.7") "0 0\n1 1\n2 2\n3 3\n4 4\n"
      forM_ methods $ \m -> checkPoints rows m [(x, x) | x <- [0, 0.7, 1.4, 2.1, 2.8, 3.5]]
    it "includes a decimal endpoint far from the origin" $ do
      rows <- run ["--linear", "--step", "0.1"] "1000 0\n1000.3 3\n"
      checkPoints rows "linear" [(1000, 0), (1000.1, 1), (1000.2, 2), (1000.3, 3)]
    it "preserves distinct coordinates for a very small step" $ do
      rows <- run ["--linear", "--step", "1e-15"] "1 1\n1.000000000000003 2\n"
      let xs = map fst (pointsFor rows "linear")
      length xs `shouldBe` 4
      and (zipWith (<) xs (drop 1 xs)) `shouldBe` True
    it "drops the oldest node before computing the next interval" $
      run ["--lagrange", "-n", "3", "--step", "0.5"] "0 0\n1 1\n2 8\n3 27\n"
        `shouldReturn` ["lagrange: 0 0", "lagrange: 0.5 -0.25", "lagrange: 1 1", "lagrange: 1.5 3", "lagrange: 2 8", "lagrange: 2.5 16", "lagrange: 3 27"]
    it "prints before EOF, uses the right middle node and flushes the last window" liveStream
  describe "Interpolation properties" $ do
    it "returns both endpoints of a line" $
      forAll genSegment $ \(a, b) ->
        close (linear a b (fst a)) (snd a) && close (linear a b (fst b)) (snd b)
    it "reproduces a straight line between arbitrary endpoints" $
      forAll genSegment $ \((a, slope), (b, offset)) ->
        forAll (choose (a, b)) $ \x ->
          let f z = slope * z + offset
           in close (linear (a, f a) (b, f b) x) (f x)
    it "reproduces all the nodes of a nonuniform window" $
      forAll (genWindow False) $
        \ps -> all (atNodes ps) [lagrange, newton]
    it "agrees for Lagrange and divided differences" $
      forAll (genWindow False) $ \ps ->
        forAll (choose (minimumX ps, maximumX ps)) $ \x -> close (lagrange ps x) (newton ps x)
    it "reproduces uniform nodes and agrees on both sides of the midpoint" $
      forAll (genWindow True) $ \ps ->
        forAll (choose (0.01, 0.49)) $ \fraction ->
          let a = minimumX ps
              b = maximumX ps
              d = fraction * (b - a)
              matches x = close (finite ps x) (lagrange ps x)
           in uniform ps && atNodes ps finite && matches (a + d) && matches (b - d)

linearArgs :: [String]
linearArgs = ["--linear", "--step", "1"]

invalidArgs :: [[String]]
invalidArgs =
  [["--step", "1"], ["--linear"], ["--newton", "--step", "1"], ["--other", "--step", "1"]]
    ++ [["--linear", "--step", h] | h <- ["0", "-1", "NaN", "Infinity", "1e999", "abc"]]
    ++ [["--newton", "--step", "1", "-n", n] | n <- ["0", "1", "-3", "2.5", "abc"]]

methods, polynomials :: [String]
methods = "linear" : polynomials
polynomials = ["lagrange", "newton", "finite"]

allArgs :: String -> String -> [String]
allArgs n h = map ("--" ++) methods ++ ["-n", n, "--step", h]

fixture :: String -> IO String
fixture name = readFile ("vmat5py/" ++ name ++ ".txt")

run :: [String] -> String -> IO [String]
run args input = do
  (code, out, err) <- readProcessWithExitCode "lab3" args input
  err `shouldBe` ""
  code `shouldBe` ExitSuccess
  pure (lines out)

reject :: [String] -> String -> Expectation
reject args input = do
  (code, _, err) <- readProcessWithExitCode "lab3" args input
  code `shouldNotBe` ExitSuccess
  err `shouldSatisfy` (not . null)

pointsFor :: [String] -> String -> [Point]
pointsFor rows name =
  [(x, y) | row <- rows, [label, a, b] <- [words row], label == name ++ ":", Just x <- [readMaybe a], Just y <- [readMaybe b]]

checkAt :: [String] -> String -> Double -> Double -> Expectation
checkAt rows name x y =
  [v | (u, v) <- pointsFor rows name, close u x] `shouldSatisfy` \vs -> length vs == 1 && all (close y) vs

checkPoints :: [String] -> String -> [Point] -> Expectation
checkPoints rows name expected = do
  let actual = pointsFor rows name
  length actual `shouldBe` length expected
  zipWithM_ check actual expected
  where
    check (x, y) (a, b) = do
      x `shouldSatisfy` close a
      y `shouldSatisfy` close b

liveStream :: Expectation
liveStream = withCreateProcess command $ \input output _ child ->
  case (input, output) of
    (Just writer, Just reader) -> do
      let send line = hPutStrLn writer line >> hFlush writer
          expect line = timeout 3000000 (hGetLine reader) `shouldReturn` Just line
      send "0 0"
      send "1 1"
      mapM_ expect ["linear: 0 0", "linear: 1 1"]
      send "2 4"
      expect "linear: 2 4"
      send "3 9"
      mapM_ expect ["linear: 3 9", "newton: 0 0", "newton: 1 1", "newton: 2 4"]
      send "4 16"
      mapM_ expect ["linear: 4 16", "newton: 3 9"]
      hClose writer
      expect "newton: 4 16"
      waitForProcess child `shouldReturn` ExitSuccess
    _ -> expectationFailure "Missing pipes"
  where
    command = (proc "lab3" (linearArgs ++ ["--newton", "-n", "4"])) {std_in = CreatePipe, std_out = CreatePipe}

close :: Double -> Double -> Bool
close a b = abs (a - b) <= 1e-8 * max 1 (max (abs a) (abs b))

atNodes :: [Point] -> ([Point] -> Double -> Double) -> Bool
atNodes ps f = all (\(x, y) -> close (f ps x) y) ps

genPoint :: Gen Point
genPoint = (,) <$> choose (-10, 10) <*> choose (-10, 10)

genSegment :: Gen (Point, Point)
genSegment = do
  p@(x, _) <- genPoint
  dx <- choose (0.5, 2)
  y <- choose (-10, 10)
  pure (p, (x + dx, y))

genWindow :: Bool -> Gen [Point]
genWindow evenly = do
  n <- chooseInt (2, 7)
  (x, y) <- genPoint
  let increments = choose (0.5, 2)
  dxs <- if evenly then replicate (n - 1) <$> increments else vectorOf (n - 1) increments
  ys <- vectorOf (n - 1) (choose (-10, 10))
  pure (zip (scanl (+) x dxs) (y : ys))

minimumX, maximumX :: [Point] -> Double
minimumX ((x, _) : _) = x
minimumX [] = 0
maximumX = minimumX . reverse
