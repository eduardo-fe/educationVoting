#!/usr/bin/env Rscript
# Linear Monte Carlo experiment: institutional alignment in fuzzy RD.
# Run from the replication project root: Rscript 13_Monte_Carlo.R
# Optional smoke test: Rscript 13_Monte_Carlo.R --test
# Test output is kept separate from publication output.



# 1. Simulation design --------------------------------------------------------

library(rdrobust)

N       <- c(5000L, 20000L)
H       <- c(3, 5, 7)
TAU     <- c(0, 0.2)
R       <- 2000L
SEED    <- 20261118L
PI_A    <- 0.70
PI_C    <- 0.22
DELTA   <- -0.5
GAMMA   <- 0.03
CODINGS <- c("month", "school_year", "yob_1958", "yob_1957")

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 0L || identical(args, "--test"))
test <- identical(args, "--test")
if (test) R <- 2L

out <- if (test) "simulation_test" else "data/simulation"
tab <- if (test) file.path(out, "tables") else "tables/simulation"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(tab, recursive = TRUE, showWarnings = FALSE)

# Match the archived R 4.6.1 / rdrobust 4.0.0 random-number defaults.

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
if (as.character(packageVersion("rdrobust")) != "4.0.0") {
	warning("Archived results used rdrobust 4.0.0; compare numerical benchmarks.")
}



# 2. Data-generating process --------------------------------------------------

cohort_codes <- function(X) {

	yob <- 1957L + floor((X + 8L)/12L)

	list(month       = as.numeric(X),
	     school_year = as.numeric(floor(X/12)),
	     yob_1958    = as.numeric(yob - 1958L),
	     yob_1957    = as.numeric(yob - 1957L))
}


# Check the mapping at the September and January boundaries.

X <- -24L:23L
cc <- cohort_codes(X)
stopifnot(cc$school_year[X == -1] == -1,
          cc$school_year[X == 0]  == 0,
          cc$yob_1958[X == 0]    == -1,
          cc$yob_1958[X == 4]    == 0,
          cc$yob_1957[X == -9]   == -1,
          cc$yob_1957[X == -8]   == 0)


simulate <- function(n) {

	X <- sample(-120L:119L, n, replace = TRUE)
	u <- runif(n)
	A <- as.integer(u < PI_A)
	C <- as.integer(u >= PI_A & u < PI_A + PI_C)
	Z <- as.integer(X >= 0L)
	D <- as.integer(A == 1L | (C == 1L & Z == 1L))
	Y0 <- GAMMA*X/12 + DELTA*A + rnorm(n)

	c(list(Y0 = Y0, D = D), cohort_codes(X))
}



# 3. Estimation --------------------------------------------------------------

fit_rd <- function(Y, D, x, h) {

	fields <- c("beta_bc", "se_robust", "ci_low", "ci_high", "p_robust", "fs_bc")

	ans <- tryCatch({

		fit <- suppressWarnings(rdrobust(y = Y, x = x, fuzzy = D, c = 0,
		                               p = 1, q = 2, h = h, b = h,
		                               kernel = "triangular", vce = "nn",
		                               masspoints = "off"))

		v <- c(as.numeric(fit$coef)[2], as.numeric(fit$se)[3],
		       as.matrix(fit$ci)[3, 1], as.matrix(fit$ci)[3, 2],
		       as.numeric(fit$pv)[3], as.numeric(fit$tau_T)[2])

		if (length(v) != 6L || any(!is.finite(v))) stop("Incomplete fit")
		v

	}, error = function(e) rep(NA_real_, 6L))

	setNames(ans, fields)
}



# 4. Monte Carlo -------------------------------------------------------------
# The loop order is deliberately identical to the archived linear experiment.
# The same draw is used at each treatment effect, bandwidth and coding.

set.seed(SEED)

results <- vector("list", length(N))

for (i in seq_along(N)) {

	n <- N[i]
	message("N = ", n, "; replications = ", R)
	rows <- vector("list", R*length(TAU)*length(H)*length(CODINGS))
	j <- 0L

	for (r in seq_len(R)) {

		d <- simulate(n)

		for (tau in TAU) {

			Y <- d$Y0 + tau*d$D

			for (h_years in H) {
				for (coding in CODINGS) {

					x <- d[[coding]]
					h <- if (coding == "month") 12*h_years + 1 else h_years + 1
					fit <- fit_rd(Y, d$D, x, h)
					j <- j + 1L

					rows[[j]] <- data.frame(N = n, rep = r, tau = tau,
					                       h_years = h_years, coding = coding,
					                       t(fit), n_left = sum(x < 0 & x > -h),
					                       n_right = sum(x >= 0 & x < h),
					                       fail = as.integer(anyNA(fit)))
				}
			}
		}

		if (r %% 100L == 0L) message("  Replication ", r, " / ", R)
	}

	results[[i]] <- do.call(rbind, rows)
}

raw <- do.call(rbind, results)
keys <- c("N", "tau", "h_years", "coding")
stopifnot(nrow(raw) == 48L*R, !anyDuplicated(raw[c(keys, "rep")]))



# 5. Monte Carlo summaries ---------------------------------------------------
# Coverage, rejection and near-zero first stages use successful fits only,
# as in the original tables. Failed fits are retained in the saved results.

cells <- split(raw, interaction(raw[keys], drop = TRUE, lex.order = TRUE))
stopifnot(length(cells) == 48L, all(lengths(lapply(cells, function(d) d$rep)) == R))

summary <- do.call(rbind, lapply(cells, function(d) {

	z <- d[d$fail == 0L, , drop = FALSE]
	stopifnot(nrow(z) > 0L)

	data.frame(d[1, keys], reps = nrow(d), valid = nrow(z),
	           fail_rate = 1 - nrow(z)/nrow(d),
	           fs_mean = mean(z$fs_bc), fs_near_zero = mean(abs(z$fs_bc) < 0.04),
	           beta_mean = mean(z$beta_bc), beta_median = median(z$beta_bc),
	           empirical_sd = sd(z$beta_bc), mean_robust_se = mean(z$se_robust),
	           coverage = mean(z$ci_low <= d$tau[1] & z$ci_high >= d$tau[1]),
	           rejection = mean(z$p_robust < 0.05),
	           rmse = sqrt(mean((z$beta_bc - d$tau[1])^2)))
}))

summary <- summary[order(summary$N, summary$tau, summary$h_years, summary$coding), ]
rownames(summary) <- NULL

# One results file retains the draws' estimates, design and software versions.

saveRDS(list(replications = raw, summary = summary,
             design = list(N = N, H = H, TAU = TAU, R = R, SEED = SEED,
                           PI_A = PI_A, PI_C = PI_C, DELTA = DELTA, GAMMA = GAMMA),
             session = sessionInfo()), file.path(out, "linear_results.rds"))

print(summary, row.names = FALSE)
if (any(raw$fail != 0L)) warning("Failed fits: ", sum(raw$fail), "; inspect summary$fail_rate")



# 6. LaTeX tables ------------------------------------------------------------

fmt <- function(x) sprintf("%.3f", x)
labels <- c(month = "Month", school_year = "School year",
            yob_1957 = "YOB (1957)", yob_1958 = "YOB (1958)")

for (tau in TAU) {

	d <- summary[summary$tau == tau, ]
	label <- paste0("sim-linear-tau-", gsub("\\.", "-", as.character(tau)))

	lines <- c("% Generated by 13_Monte_Carlo.R",
	           "\\begin{table}[!htbp]", "\\centering", "\\scriptsize",
	           sprintf("\\caption{Linear DGP: RBC simulation (true effect $\\tau=%s$)}", tau),
	           paste0("\\label{tab:", label, "}"),
	           "\\begin{tabular}{rrlrrrrrr}", "\\hline\\hline",
	           "$N$ & $h$ & Coding & Rep. & FS & $\\Pr(|FS|<0.04)$ & Median & Coverage & Rejection \\\\",
	           "\\midrule")

	for (i in seq_len(nrow(d))) {

		x <- d[i, ]
		lines <- c(lines, paste0(paste(c(x$N, x$h_years, labels[x$coding], x$reps,
		                               fmt(x$fs_mean), fmt(x$fs_near_zero),
		                               fmt(x$beta_median), fmt(x$coverage), fmt(x$rejection)),
		                             collapse = " & "), " \\\\"))
	}

	lines <- c(lines, "\\hline\\hline", "\\end{tabular}",
	           "\\par\\vspace{3pt}\\begin{minipage}{0.75\\textwidth}\\footnotesize\\raggedright",
	           "Notes: FS is the mean bias-corrected first stage. Near-zero is the fraction with absolute estimated first stage below 0.04 (descriptive threshold, not a formal weak-IV test). Coverage and rejection use nominal 95\\% RBC confidence intervals and tests. Ratios can be unstable when the estimated first stage approaches zero; the median is reported for robustness. Different rows can have substantially different Monte Carlo precision.\\end{minipage}",
	           "\\end{table}")

	writeLines(lines, file.path(tab, paste0("table_", label, ".tex")))
}
