module Main (main) where

import Data.Char (isSpace, toLower)
import Data.List (dropWhileEnd, nub)
import Data.Maybe (fromMaybe)
import Interpolation (Point)
import Numeric (showFFloat)
import Stream
import System.Environment (getArgs)
import System.Exit (die)
import System.IO (BufferMode (LineBuffering), hSetBuffering, isEOF, stdout)
import Text.Read (readMaybe)

main :: IO ()
main = do
  hSetBuffering stdout LineBuffering
  args <- getArgs
  (methods, h, n) <- either die pure (parseArgs args)
  first <- readPoint
  case first of
    Nothing -> pure ()
    Just p -> loop (fst p) (map (start n h p) methods)

parseArgs :: [String] -> Either String ([Method], Double, Int)
parseArgs = parse [] Nothing Nothing
  where
    parse methods h n [] = do
      spacing <- maybe (Left "Укажите --step") Right h
      case (methods, n) of
        ([], _) -> Left "Выберите метод интерполяции"
        (_, Nothing) | any (/= Linear) methods -> Left "Для многочленов укажите -n"
        _ -> Right (nub (reverse methods), spacing, fromMaybe 2 n)
    parse methods Nothing n ("--step" : value : rest)
      | Just h <- number value, h > 0 = parse methods (Just h) n rest
      | otherwise = Left "--step должен быть положительным конечным числом"
    parse methods h Nothing ("-n" : value : rest)
      | Just n <- readMaybe value,
        n >= 2,
        n <= toInteger (maxBound :: Int) =
          parse methods h (Just (fromInteger n)) rest
      | otherwise = Left "-n должно быть целым числом от 2"
    parse methods h n (flag : rest)
      | Just m <- lookup flag flags = parse (m : methods) h n rest
      | otherwise = Left ("Неверный аргумент: " ++ flag)
    flags = [("--linear", Linear), ("--lagrange", Lagrange), ("--newton", Newton), ("--finite", Finite)]

number :: String -> Maybe Double
number s = case readMaybe s of
  Just x | not (isNaN x || isInfinite x) -> Just x
  _ -> Nothing

readPoint :: IO (Maybe Point)
readPoint = do
  done <- isEOF
  if done
    then pure Nothing
    else do
      line <- getLine
      if all isSpace line
        then readPoint
        else case parsePoint line of
          Just p -> pure (Just p)
          Nothing -> die "Ожидаются два конечных числа x y"

parsePoint :: String -> Maybe Point
parsePoint line = case break (== ';') line of
  (a, ';' : b) -> (,) <$> number a <*> number b
  _ -> case words line of
    [a, b] -> (,) <$> number a <*> number b
    _ -> Nothing

loop :: Double -> [Window] -> IO ()
loop previous windows = do
  point <- readPoint
  case point of
    Nothing -> mapM_ (\w -> output w (finish w)) windows
    Just p@(x, _)
      | x <= previous -> die "Координаты x должны строго возрастать"
      | otherwise -> do
          results <- either die pure (traverse (advance p) windows)
          mapM_ (uncurry output) results
          loop x (map fst results)

output :: Window -> [Point] -> IO ()
output window = mapM_ printPoint
  where
    label = map toLower (show (method window))
    format = formatNumber (step window)
    printPoint (x, y) = putStrLn (label ++ ": " ++ format x ++ " " ++ format y)

formatNumber :: Double -> Double -> String
formatNumber _ 0 = "0"
formatNumber h x
  | abs x < 1e-4 || abs x >= 1e15 = show x
  | otherwise = dropWhileEnd (== '.') (dropWhileEnd (== '0') decimal)
  where
    precision = if h < 1e-13 then Nothing else Just 14
    decimal = showFFloat precision x ""
