# Checks that the ParSlet functions reproduce the inline formulas the scripts
# used before the refactor, bit for bit. Run from the repository root:
#   Rscript tests/test_parslet.R
source("R/parslet.R")

set.seed(1)
X <- as.data.frame(matrix(rexp(200 * 50) * rbinom(200 * 50, 1, 0.4), 200, 50))
X$status <- factor(sample(c("Health", "Nonhealth"), 200, replace = TRUE))
imp <- rexp(50)
feat <- colnames(X)[1:50]

# prevalence: old code was colSums(train > 0) / nrow(train) on the full table
old_prev <- suppressWarnings(colSums(X > 0) / nrow(X))[feat]
stopifnot(identical(parslet_prevalence(X)[feat], old_prev))

# score, alpha = 2.5 and alpha = 1, including the as.numeric() wrapping
prev <- old_prev
stopifnot(identical(parslet_score(imp, unname(prev)), imp * as.numeric(unname(prev))^2.5))
stopifnot(identical(parslet_score(imp, unname(prev), alpha = 1), imp * unname(prev)))
stopifnot(identical(parslet_score(imp, prev, alpha = 1), imp * as.numeric(prev)))

# a missing prevalence (feature not found by match()) stays NA, as before
p_na <- unname(prev); p_na[3] <- NA
stopifnot(identical(parslet_score(imp, p_na), imp * p_na^2.5))

# named vectors are aligned by name
stopifnot(identical(unname(parslet_score(setNames(imp, feat), rev(prev))),
                    imp * as.numeric(prev)^2.5))

# selection, as in Run_Fig6 / Run_FigS3 (ties in input order, like order())
top_n <- floor(0.1 * length(imp))
old_sel <- feat[order(imp * prev^2.5, decreasing = TRUE)[1:top_n]]
stopifnot(identical(parslet_select(imp, prev, features = feat, top_n = top_n), old_sel))
stopifnot(identical(parslet_select(setNames(imp, feat), prev), old_sel))
tied <- rep(1, 50)
stopifnot(identical(parslet_select(tied, rep(0.5, 50), features = feat), feat[1:5]))

cat("All ParSlet unit checks passed\n")
