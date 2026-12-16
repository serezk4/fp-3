module Stream
  ( Method (..),
    Window,
    method,
    step,
    start,
    advance,
    finish,
  )
where

import Interpolation

data Method = Linear | Lagrange | Newton | Finite deriving (Eq, Show)

data Window = Window
  { method :: Method,
    size :: Int,
    nodes :: [Point],
    origin :: Double,
    step :: Double,
    next :: Integer
  }

start :: Int -> Double -> Point -> Method -> Window
start n h p m = Window m width [p] (fst p) h 0
  where
    width = if m == Linear then 2 else n

advance :: Point -> Window -> Either String (Window, [Point])
advance p window
  | length points < n = Right (updated, [])
  | method window == Finite && not (uniform points) = Left "--finite требует равноотстоящих узлов"
  | otherwise = Right (emit updated (drop (n `div` 2) points))
  where
    n = size window
    previous = nodes window
    points
      | length previous == n = drop 1 previous ++ [p]
      | otherwise = previous ++ [p]
    updated = window {nodes = points}

finish :: Window -> [Point]
finish window
  | length points < size window = []
  | otherwise = snd (emit window (reverse points))
  where
    points = nodes window

emit :: Window -> [Point] -> (Window, [Point])
emit window ((bound, _) : _) =
  (window {next = end + 1}, [(x, f x) | x <- grid])
  where
    f = interpolate (method window) (nodes window)
    x0 = origin window
    h = step window
    ticks = (bound - x0) / h
    tolerance = min 0.25 (1e-15 * max (abs x0) (abs bound) / h)
    end = floor (ticks + tolerance)
    grid = [min bound (x0 + fromInteger k * h) | k <- [next window .. end]]
emit window [] = (window, [])

interpolate :: Method -> [Point] -> Double -> Double
interpolate Linear [a, b] = linear a b
interpolate Lagrange ps = lagrange ps
interpolate Newton ps = newton ps
interpolate Finite ps = finite ps
interpolate Linear _ = const 0
