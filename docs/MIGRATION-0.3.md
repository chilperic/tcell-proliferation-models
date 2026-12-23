# A corrected start for the Smith-Martin model in 0.3.0

`simulate_smith_martin()` and `fit_smith_martin()` now use `history = "zero"` by default.

**What was wrong.** The delayed term asks how many cells began to divide one delay earlier. For times before zero, `history = "constant"` answered: as many as at time zero. So divisions finished that had never begun, and they were taken from the undivided cells, which could fall below zero.

**What to do.** Fits and curves made with 0.2.0 or earlier should be run again. To reproduce an old run, pass `history = "constant"` (and `legacy_survival = TRUE` where the thesis scripts used it). With a very short delay the two starts give almost the same result.

**What was not done.** The fits in the thesis have not been repeated with the new start.
