module Stream
  ( Method (..),
    Window,
    method,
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
    points = drop (length previous + 1 - n) previous ++ [p]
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
    ticks = (bound - origin window) / step window
    end = floor (ticks + min 0.25 (1e-14 * max 1 ticks))
    grid = [min bound (origin window + fromInteger k * step window) | k <- [next window .. end]]
emit window [] = (window, [])

interpolate :: Method -> [Point] -> Double -> Double
interpolate Linear [a, b] = linear a b
interpolate Lagrange ps = lagrange ps
interpolate Newton ps = newton ps
interpolate Finite ps = finite ps
interpolate Linear _ = const 0
