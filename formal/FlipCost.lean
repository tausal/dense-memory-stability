namespace IsingMemory

/-! The simulations never evaluate the energy directly. They use closed forms
for the change of one term (s · u)^p when a single spin flips, computed by
`flip_polynomials` and `fields_by_load` in `dense_memory.py`. Flipping site i
changes the overlap q by -2x, where x = s_i u_i is ±1. -/

/-- The cubic flip: weight 6q² + 8 on x and offset 12q. -/
theorem cubicFlip (q x : Int) (hx : x = 1 ∨ x = -1) :
    q ^ 3 - (q - 2 * x) ^ 3 = (6 * q ^ 2 + 8) * x - 12 * q := by
  rcases hx with rfl | rfl <;> grind

/-- The quintic flip, the next degree the kernel supports. -/
theorem quinticFlip (q x : Int) (hx : x = 1 ∨ x = -1) :
    q ^ 5 - (q - 2 * x) ^ 5 = (10 * q ^ 4 + 80 * q ^ 2 + 32) * x - (40 * q ^ 3 + 80 * q) := by
  rcases hx with rfl | rfl <;> grind

/-- The target's own term in the corrupted-cue field: with q = N - 2|D| and
e = ±1 the cue's agreement with the target at site i, the form
6 (q - e)² + 2 used in `simulate_noisy_cue.py` is the cubic flip of q. -/
theorem cueTargetTerm (q e : Int) (he : e = 1 ∨ e = -1) :
    6 * (q - e) ^ 2 + 2 = (6 * q ^ 2 + 8) - 12 * q * e := by
  rcases he with rfl | rfl <;> grind

end IsingMemory
