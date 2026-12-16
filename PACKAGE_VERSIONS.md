# Package versions

The original scripts only note `R 4.0.3`; the exact package versions used for
the paper were not recorded.

The refactor (shared `R/parslet.R`, relative paths) was checked with
`tests/verify_refactor.sh`, which re-ran the effect-size-0.2 simulation
pipeline with the scripts before and after the change and found every output
byte-identical. That check used:

| Software | Version |
|---|---|
| R | 4.3.3 (2024-02-29), x86_64 Ubuntu 24.04 |
| randomForest | 4.7-1.1 |
| pROC | 1.18.5 |
| ggplot2 | 3.4.4 (loaded, not used in the computations) |

Random Forest output depends on the randomForest version and on R's random
number generator (`RNGkind()`; R >= 3.6.0 uses "Rejection" sampling), so a
re-run with other versions may give slightly different importances.

Each `Run_*.R` script now writes the full `sessionInfo()` to
`results/sessionInfo/<script>.txt`, so new results carry their own record.
