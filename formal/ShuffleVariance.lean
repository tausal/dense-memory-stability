namespace IsingMemory

/-! Entries in one coincidence class of a correlation tensor are averaged by
site permutations. This lemma gives the loss of squared norm in one class.
Integer entries allow an arbitrary common denominator to be cleared. -/

def squares (xs : List Int) : Int :=
  (xs.map (fun x => x * x)).sum

def residualSquares (xs : List Int) (a b : Int) : Int :=
  (xs.map (fun x => (a * x - b) * (a * x - b))).sum

private theorem expandResiduals (xs : List Int) (a b : Int) :
    residualSquares xs a b =
      a * a * squares xs - 2 * a * b * xs.sum + (xs.length : Int) * b * b := by
  induction xs with
  | nil => simp [residualSquares, squares]
  | cons x xs ih =>
    simp [residualSquares, squares] at *
    grind

/-- Denominator-cleared orbit variance identity. For a nonempty list of
length n and sum s, divide by n² to obtain
sum (x - s/n)² = sum x² - s²/n. -/
theorem orbitVariance (xs : List Int) :
    residualSquares xs xs.length xs.sum =
      (xs.length : Int) * ((xs.length : Int) * squares xs - xs.sum * xs.sum) := by
  rw [expandResiduals]
  grind

/-- Magnitude of the flip-cost contribution of a single competitor. -/
def flipWeight (q x : Int) : Int := 6 * (q - x)^2 + 2

/-- The finite-size polynomial for one competitor, multiplied by 2N.
For an overlap q on N binary sites the two site counts are (N ± q)/2.
Clearing denominators also makes this a polynomial identity on integers. -/
theorem cubicWeightPolynomial (N q : Int) :
    (N + q) * (flipWeight q 1)^2 + (N - q) * (flipWeight q (-1))^2 =
      2 * (36 * (N - 4) * q^4 + (240 * N - 192) * q^2 + 64 * N) := by
  unfold flipWeight
  grind

end IsingMemory
