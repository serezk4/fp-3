module Interpolation
  ( Point,
    linear,
    lagrange,
    newton,
    uniform,
    finite,
  )
where

type Point = (Double, Double)

linear :: Point -> Point -> Double -> Double
linear (a, u) (b, v) x = u + (v - u) * ((x - a) / (b - a))

lagrange :: [Point] -> Double -> Double
lagrange points x = sum [y * basis a | (a, y) <- points]
  where
    basis a = product [(x - b) / (a - b) | (b, _) <- points, b /= a]

newton :: [Point] -> Double -> Double
newton points = evaluate
  where
    (xs, ys) = unzip points
    coefficients = divided (drop 1 xs) ys
    divided _ [] = []
    divided right row@(y : rest) =
      y : divided (drop 1 right) (zipWith (/) (zipWith (-) rest row) (zipWith (-) right xs))
    evaluate x = foldr (\(a, c) p -> c + (x - a) * p) 0 (zip xs coefficients)

uniform :: [Point] -> Bool
uniform ((a, _) : second@(b, _) : rest) = all close steps
  where
    h = b - a
    steps = zipWith (-) (map fst rest) (map fst (second : rest))
    close d = abs (d - h) <= 1e-9 * max (abs h) (abs d)
uniform _ = True

finite :: [Point] -> Double -> Double
finite points = case (points, reverse points) of
  ((a, _) : _, reversed@((b, _) : _)) ->
    let forward = fromEdge points
        backward = fromEdge reversed
     in \x -> if x - a <= b - x then forward x else backward x
  _ -> const 0

fromEdge :: [Point] -> Double -> Double
fromEdge points@((a, _) : (b, _) : _) = evaluate
  where
    coefficients = differences (map snd points)
    differences [] = []
    differences row@(y : rest) = y : differences (zipWith (-) rest row)
    evaluate x = sum (zipWith (*) coefficients factors)
      where
        t = (x - a) / (b - a)
        factors = scanl (\p k -> p * (t - k + 1) / k) 1 [1 ..]
fromEdge [(_, y)] = const y
fromEdge [] = const 0
