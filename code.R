#' ---
#' title: "Replication code for: R Packages for Optimal Stratified Sampling: A Comparative Review"
#' author: "Marco Ballin, Giulio Barcaroli"
#' output:
#'   html_document:
#'     toc: true
#' ---
#'
#' Standalone replication script for all the results of the paper (Sections
#' 4 and 5: Tables 2-5, Figures 1-6 and the numbers quoted in the text).
#' The HTML output (code.html) is produced with `knitr::spin("code.R")`.
#'
#' **Modes** (setting `mode` below):
#'
#' * `"saved"` (default): the results of the computations are read from the
#'   files in `results/` (`results_dir`), and all the tables, figures and numbers are rebuilt.
#'   The code of the paper (Section 5.1 and the example of Section 5.3) is
#'   always executed: about 15 minutes in total.
#' * `"quick"`: all the computations are performed with light settings of the
#'   algorithms (results similar but not identical to those of the paper,
#'   saved in separate files with suffix `_quick`): about 30 minutes.
#' * `"full"`: all the computations are performed with the settings of the
#'   paper: about 2.3 hours for the main run, 50 minutes for the additional
#'   runs of stratbr and 18 hours for the 20 replications, about 21 hours
#'   in total (Windows 10 PC).
#'   The replications are saved after each replication: if the computation is
#'   interrupted, running the script again resumes it from the first missing
#'   replication. The three parts can also be computed separately (flags
#'   `compute_main`, `compute_stratbr_n`, `compute_replications`).
#'
#' **Required packages**: stratification, SamplingStrata (>= 1.6, with the
#' argument `mut_factor` of `optimStrata()`), stratifyR,
#' stratbr, cranlogs (only to download the CRAN statistics again), dplyr,
#' tidyr, ggplot2, GGally, scales.
#'
#' **Random numbers**: every random computation is preceded by `set.seed()`.
#' stratbr draws its random numbers in the main R process and uses a
#' snowfall cluster (`sb_cores` CPUs) to solve the integer allocations.

#+ setup, message = FALSE, warning = FALSE
## =============================================================================
## 0. Settings
## =============================================================================
mode <- "saved"                    # "saved", "quick" or "full"

compute_main         <- mode != "saved"   # main run (Section 5.4)
compute_stratbr_n    <- mode != "saved"   # stratbr with nominal n = final n
compute_replications <- mode != "saved"   # replications (Section 5.5)
run_example          <- TRUE              # example of Section 5.3 (~11 minutes)
download_cran_stats  <- FALSE             # TRUE: query cranlogs again

n_rep    <- if (mode == "quick") 2 else 20   # replications (seeds 1001, ...)
sb_cores <- 2                                # CPUs used by stratbr
L_grid   <- c(10, 15, 20)                    # numbers of strata H

if (mode == "quick") {
  ga_iter <- 10;  ga_pops <- 10; ga_mut_chance <- 0.2; ga_mut_factor <- 0.05
  kozak_rep <- 1; kozak_maxiter <- 10000
  sb_pop <- 10;   sb_gen <- 5
} else {
  ga_iter <- 150; ga_pops <- 20; ga_mut_chance <- 0.2; ga_mut_factor <- 0.05
  kozak_rep <- 20; kozak_maxiter <- 100000
  sb_pop <- 50;   sb_gen <- 100
}
base_cv <- 0.05
scenario_cv_values <- c(0.05, 0.05, 0.05, 0.01)
target_cv <- base_cv

fig_dir <- "figures"     # folder of the figures ("../figures": folder of the paper)
results_dir <- "results"   # use a new folder for a new full computation
dir.create(results_dir, showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)       # CRAN download data
dir.create(fig_dir, showWarnings = FALSE)
sfx <- if (mode == "quick") "_quick" else ""
file_main  <- file.path(results_dir, paste0("main", sfx, ".rds"))
file_sbn   <- file.path(results_dir, paste0("stratbr_n", sfx, ".rds"))
file_rep   <- file.path(results_dir, paste0("replications", sfx, ".rds"))
file_cran  <- file.path("results", "cran_downloads.csv")      # data of Section 4
file_cran2 <- file.path("results", "cran_downloads_2018.csv")

suppressPackageStartupMessages({
  library("stratification")
  library("SamplingStrata")
  library("dplyr")
  library("tidyr")
  library("ggplot2")
})

## prepareSuggestion() of SamplingStrata (version >= 1.6) builds the
## suggested solutions for the genetic algorithm.
fn <- "prepareSuggestion"
if (!(fn %in% getNamespaceExports("SamplingStrata")) ||
    !("active" %in% names(formals(getExportedValue("SamplingStrata", fn)))))
  stop("Install a version of SamplingStrata that exports the new ",
       "prepareSuggestion() (GitHub commit 36f5881 or later, or CRAN 1.6)")
if (!("mut_factor" %in% names(formals(optimStrata))))
  stop("Install a version of SamplingStrata in which optimStrata() has the ",
       "argument mut_factor (version 1.6 after commit d1851f9, or CRAN 1.6)")

## Provenance of the computed results: version and origin of SamplingStrata,
## settings of all the methods and design of the experiment. For a build
## installed from a local source, whose description has no commit, set
## ss_build to the commit or release used.
ss_build <- "CRAN release"
desc <- packageDescription("SamplingStrata")
provenance <- list(
  SamplingStrata = as.character(packageVersion("SamplingStrata")),
  SamplingStrata_origin = c(Repository = desc$Repository, RemoteSha = desc$RemoteSha,
                            Packaged = desc$Packaged,
                            Publication = desc$`Date/Publication`, build = ss_build),
  other_packages = sapply(c("stratification", "stratifyR", "stratbr"),
                          function(p) as.character(packageVersion(p))),
  mode = mode, L_grid = L_grid, scenario_cv = scenario_cv_values,
  scenarios = c("Y1+Y2+Y3+Y4", "Y1+Y2+Y4", "Y1+Y4", "Y4"), N = 10000, seed = 1234,
  ga_iter = ga_iter, ga_pops = ga_pops, ga_mut_chance = ga_mut_chance,
  ga_mut_factor = ga_mut_factor,
  kozak_rep = kozak_rep, kozak_maxiter = kozak_maxiter,
  sb_pop = sb_pop, sb_gen = sb_gen, sb_cores = sb_cores)
str(provenance)
cat("Mode:", mode, "\n")

## Before any computation: the results already in results_dir must have been
## computed with the same provenance, otherwise use a new results_dir
for (f in c(file_main, file_sbn, file_rep)) {
  if ((compute_main || compute_stratbr_n || compute_replications) && file.exists(f) &&
      !identical(readRDS(f)$provenance, provenance))
    stop(f, " was computed with a different version or settings: ",
         "set results_dir to a new (empty) folder")
}

#' # Section 4: CRAN downloads (Table 2, Figure 1)
#'
#' Daily downloads from the RStudio/Posit CRAN mirror, 2024-11-01 to
#' 2026-11-07, retrieved with cranlogs and saved in
#' `results/cran_downloads.csv` (set `download_cran_stats <- TRUE` to query
#' cranlogs again).

#+ downloads
pkgs <- c("stratification", "SamplingStrata", "stratifyR", "stratbr")
if (!download_cran_stats && !all(file.exists(c(file_cran, file_cran2))))
  stop(file_cran, " and ", file_cran2, " are required: ",
       "set download_cran_stats <- TRUE to query cranlogs")
if (download_cran_stats) {
  dl <- cranlogs::cran_downloads(pkgs, from = "2024-11-01", to = "2026-11-07")
  write.csv(dl[, c("date", "count", "package")], file_cran, row.names = FALSE)
  dl2 <- cranlogs::cran_downloads(pkgs, from = "2018-01-01", to = "2026-11-05")
  write.csv(dl2[, c("date", "count", "package")], file_cran2, row.names = FALSE)
}
dl <- read.csv(file_cran)
dl$date <- as.Date(dl$date)
## two consecutive years ending on the last day available (365 days each)
w1 <- c(as.Date("2024-11-08"), as.Date("2025-11-07"))
w2 <- c(as.Date("2025-11-08"), as.Date("2026-11-07"))
days1 <- as.numeric(diff(w1)) + 1; days2 <- as.numeric(diff(w2)) + 1
table2 <- dl %>% group_by(package) %>%
  summarise(total_w1 = sum(count[date >= w1[1] & date <= w1[2]]),
            total_w2 = sum(count[date >= w2[1] & date <= w2[2]]),
            .groups = "drop") %>%
  mutate(total = total_w1 + total_w2) %>%
  mutate(per_day_w1 = round(total_w1 / days1, 1),
         per_day_w2 = round(total_w2 / days2, 1),
         percent = round(100 * total / sum(total), 1),
         change_per_day_pct = round(100 * (total_w2 / days2) / (total_w1 / days1) - 100)) %>%
  arrange(desc(total))
c(days_window1 = days1, days_window2 = days2)
as.data.frame(table2)
colSums(table2[, c("total_w1", "total_w2", "total")])
round(table2$total[1] / table2$total[table2$package == "stratifyR"], 1)  # stratification / stratifyR
round(table2$total[table2$package == "SamplingStrata"] /
        table2$total[table2$package == "stratifyR"], 1)              # SamplingStrata / stratifyR
dl2 <- read.csv(file_cran2)
print(tapply(dl2$count, dl2$package, sum))       # 2018-01-01 to 2026-11-05

#+ figure1, fig.width = 8, fig.height = 5
p1 <- ggplot(table2, aes(x = reorder(package, -total), y = total)) +
  geom_col(width = 0.6, fill = "#1f4e79") +
  geom_text(aes(label = paste0(scales::comma(total), " (", percent, "%)")),
            vjust = -0.4) +
  scale_y_continuous(labels = scales::comma,
                     expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Downloads") + theme_minimal()
p1
ggsave(file.path(fig_dir, "cran_downloads_bar.png"), p1, width = 8, height = 5, dpi = 300)

#' # Section 5.1: simulated population (Figures 2 and 3)
#'
#' Code of the paper.

#+ population
N <- 10000
set.seed(1234)
Y4 <- round(rlnorm(N, meanlog = 3, sdlog = 1.2)) + 1
sigma_Y1 <- 0.40; sigma_Y2 <- 1.27; beta_Y3 <- 2
Y1 <- pmax(10, Y4 * 1500 * exp(sigma_Y1 * rnorm(N) - sigma_Y1^2 / 2) +
             rnorm(N, 0, 500))
Y2 <- pmax(0, Y4 * 100 * exp(sigma_Y2 * rnorm(N) - sigma_Y2^2 / 2) +
             rnorm(N, 0, 5000))
Y3 <- pmax(0, rlnorm(N, meanlog = 5, sdlog = 1.5) + beta_Y3 * Y4 +
             rnorm(N, 0, 100))
frame_data <- data.frame(ID = 1:N, Y1 = Y1, Y2 = Y2, Y3 = Y3, Y4 = Y4)

all_vars <- c("Y1", "Y2", "Y3", "Y4")
cor_mat <- cor(frame_data[, all_vars])
round(cor_mat, 2)
round(cor(frame_data[, all_vars], method = "spearman")[, "Y4"], 2)
mean_abs_cor <- sapply(all_vars, function(v) mean(abs(cor_mat[v, setdiff(all_vars, v)])))
round(mean_abs_cor, 2)
c(median_Y4 = median(Y4), mean_Y4 = round(mean(Y4), 1), max_Y4 = max(Y4),
  zeros_Y2_pct = round(100 * mean(Y2 == 0), 1))

#+ figure2, fig.width = 5, fig.height = 4.2
cor_df <- expand.grid(row = all_vars, col = all_vars, stringsAsFactors = FALSE)
cor_df$r <- cor_mat[cbind(cor_df$row, cor_df$col)]
p2 <- ggplot(cor_df, aes(x = col, y = factor(row, levels = rev(all_vars)), fill = r)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", r),
                colour = ifelse(r > 0.6, "white", "black")), size = 4) +
  scale_colour_identity() +
  scale_fill_gradient(low = "#f7fbff", high = "#08306b", limits = c(0, 1),
                      name = "Pearson r") +
  labs(x = NULL, y = NULL) + coord_fixed() + theme_minimal()
p2
ggsave(file.path(fig_dir, "cor_matrix_Y4.png"), p2, width = 5, height = 4.2, dpi = 300)

#+ figure3, fig.width = 8, fig.height = 7.5
log_data <- log1p(frame_data[, all_vars])
names(log_data) <- paste0("log(1+", all_vars, ")")
set.seed(1234)
log_data <- log_data[sample(nrow(log_data), 2000), ]
p3 <- GGally::ggpairs(
  log_data,
  upper = list(continuous = GGally::wrap("points", size = 0.3, alpha = 0.2)),
  lower = list(continuous = GGally::wrap("points", size = 0.3, alpha = 0.2)),
  diag  = list(continuous = GGally::wrap("densityDiag", fill = "grey80",
                                         colour = "steelblue"))) +
  theme_minimal()
p3
ggsave(file.path(fig_dir, "scatter_matrix_log.png"), p3, width = 8, height = 7.5, dpi = 300)

#' # Section 5.3: example (scenario 2, H = 15)
#'
#' Code of the paper. Expected values (full run of the paper): GA 112 units,
#' Kozak on Y2 682 units, stratifyR 685 units, stratbr (n = 1000) about 702
#' units. stratifyR may print messages such as `simpleError in optim(...)`:
#' they come from the fitting of candidate distributions that fails for some
#' families, are handled inside the package and do not affect the results.

#+ example
if (run_example) {
  targets <- c("Y1", "Y2", "Y4")          # scenario 2
  H <- 15
  target_cv <- 0.05
  k <- length(targets)
  errors <- data.frame(DOM = "DOM1", t(rep(target_cv, k)), domainvalue = 1)
  names(errors)[2:(k + 1)] <- paste0("CV", 1:k)

  tf <- frame_data[, targets]
  frame_ss <- data.frame(ID = frame_data$ID,
    setNames(tf, paste0("X", 1:k)), setNames(tf, paste0("Y", 1:k)),
    domainvalue = 1)
  set.seed(1234)
  sugg <- prepareSuggestion(frame_ss, nStrata = H)
  set.seed(1234)
  sol <- optimStrata(method = "continuous", framesamp = frame_ss,
    errors = errors, nStrata = H, suggestions = sugg,
    iter = 150, pops = 20, mut_chance = 0.2, mut_factor = 0.05,
    writeFiles = FALSE, showPlot = FALSE)
  ga_strata <- sol$framenew$LABEL[match(frame_data$ID, sol$framenew$ID)]

  v <- "Y2"
  x <- frame_data[[v]]
  set.seed(1234)
  b_kozak <- strata.LH(x = x, CV = target_cv, Ls = H, algo = "Kozak",
    algo.control = list(maxiter = 100000, rep = 20))$bh
  b_stratifyR <- stratifyR::strata.data(data = x, h = H, n = 1000,
    method = "cobyla")$OSB[-H]
  b_stratbr <- stratbr::stratbr(X = x, H = H, n = 1000, tampop = 50,
    totgen = 100, cores = 2)$bk
  to_strata <- function(x, b)
    findInterval(x, sort(unique(b)), left.open = TRUE) + 1
  kozak_strata <- to_strata(x, b_kozak)
  stratifyR_strata <- to_strata(x, b_stratifyR)
  stratbr_strata <- to_strata(x, b_stratbr)

  evaluate_partition <- function(strata, targets, errors) {
    k <- length(targets)
    fk <- data.frame(X1 = as.integer(factor(strata)),
      setNames(frame_data[, targets, drop = FALSE], paste0("Y", 1:k)),
      domainvalue = 1)
    s <- buildStrataDF(fk, progress = FALSE, verbose = FALSE)
    S <- paste0("S", 1:k); M <- paste0("M", 1:k)
    s[S] <- lapply(s[S], function(z) z * ifelse(s$N > 1,
      sqrt(s$N / (s$N - 1)), 1))
    nh <- bethel(s, errors, minnumstrat = 2, realAllocation = TRUE)
    nh <- pmin(s$N, pmax(pmin(2, s$N), ceiling(as.numeric(nh) - 1e-9)))
    W <- s$N / sum(s$N)
    cv <- sapply(1:k, function(j) sqrt(sum(W^2 * (1 / nh - 1 / s$N) *
      s[[S[j]]]^2)) / abs(sum(W * s[[M[j]]])))
    list(n = sum(nh), strata = nrow(s), cv = cv)
  }
  partitions <- list(GA = ga_strata, Kozak = kozak_strata,
    stratifyR = stratifyR_strata, stratbr = stratbr_strata)
  print(sapply(partitions, function(s) evaluate_partition(s, targets, errors)$n))
}

#' # Functions used in the complete computation
#'
#' The same common evaluation as `evaluate_partition()` above, returning also
#' the continuous Bethel sample size, the number of strata and all the CVs.

#+ functions
scenarios <- list(
  "4 targets (Y1, Y2, Y3, Y4)" = c("Y1", "Y2", "Y3", "Y4"),
  "3 targets (Y1, Y2, Y4)"     = c("Y1", "Y2", "Y4"),
  "2 targets (Y1, Y4)"         = c("Y1", "Y4"),
  "1 target (Y4)"              = c("Y4"))
scenario_cv <- setNames(scenario_cv_values, names(scenarios))
scenario_lab <- setNames(c("Scenario 1: Y1-Y4, CV 5%", "Scenario 2: Y1, Y2, Y4, CV 5%",
                           "Scenario 3: Y1, Y4, CV 5%", "Scenario 4: Y4, CV 1%"),
                         names(scenarios))
uni_methods <- c("Kozak", "stratifyR", "stratbr")
rule_var <- names(which.max(mean_abs_cor))      # correlation rule: Y4

make_errors <- function(k) {
  errors <- data.frame(DOM = "DOM1")
  for (i in seq_len(k)) errors[[paste0("CV", i)]] <- target_cv
  errors$domainvalue <- 1
  errors
}
target_frame <- function(targets)
  setNames(frame_data[, targets, drop = FALSE], paste0("Y", seq_along(targets)))
cv_eq1 <- function(Nh, nh, Sh, Mh) {
  Wh <- Nh / sum(Nh)
  sqrt(sum(Wh^2 * (1 / nh - 1 / Nh) * Sh^2)) / abs(sum(Wh * Mh))
}
eval_full <- function(strata, targets) {
  k <- length(targets)
  strata <- as.integer(factor(strata))
  s <- buildStrataDF(data.frame(X1 = strata, target_frame(targets), domainvalue = 1),
                     progress = FALSE, verbose = FALSE)
  S <- paste0("S", seq_len(k)); M <- paste0("M", seq_len(k))
  s[S] <- lapply(s[S], function(z) z * ifelse(s$N > 1, sqrt(s$N / (s$N - 1)), 1))
  nh <- as.numeric(bethel(s, make_errors(k), minnumstrat = 2, realAllocation = TRUE))
  nh_int <- pmin(s$N, pmax(pmin(2, s$N), ceiling(nh - 1e-9)))
  cv <- sapply(seq_len(k), function(j) cv_eq1(s$N, nh_int, s[[S[j]]], s[[M[j]]]))
  list(L_eff = nrow(s), n_real = sum(nh), n_int = sum(nh_int), cv = cv,
       n_min2 = sum(nh_int == 2 & s$N > 2))
}
strata_from_breaks <- function(x, breaks)
  findInterval(x, sort(unique(breaks)), left.open = TRUE) + 1

boundaries_cache <- list()
get_boundaries <- function(method, v, L, seed = 1234, n_nominal = 1000) {
  key <- paste(method, v, L)
  if (method == "Kozak" && target_cv != base_cv) key <- paste(key, target_cv)
  if (seed != 1234) key <- paste(key, "seed", seed)
  if (n_nominal != 1000) key <- paste(key, "n", n_nominal)
  if (!is.null(boundaries_cache[[key]])) return(boundaries_cache[[key]])
  x <- frame_data[[v]]
  t0 <- Sys.time()
  bk <- tryCatch({
    if (method == "Kozak") {
      set.seed(seed)
      strata.LH(x = x, CV = target_cv, Ls = L, algo = "Kozak",
                algo.control = list(maxiter = kozak_maxiter, rep = kozak_rep))$bh
    } else if (method == "stratifyR") {
      stratifyR::strata.data(data = x, h = L, n = 1000, method = "cobyla")$OSB[-L]
    } else {
      set.seed(seed)
      stratbr::stratbr(X = x, H = L, n = n_nominal, tampop = sb_pop,
                       totgen = sb_gen, cores = sb_cores)$bk
    }
  }, error = function(e) {
    message(method, " on ", v, " (H = ", L, ") failed: ", conditionMessage(e)); NULL })
  res <- list(breaks = bk, time = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  boundaries_cache[[key]] <<- res
  res
}
seed_labels <- function(frame_ss, sugg, which) {
  xv <- grep("^X[0-9]+$", names(frame_ss), value = TRUE)
  xv <- xv[order(as.integer(sub("^X", "", xv)))]
  sg <- sugg[[paste0("suggestions", which)]]
  H  <- length(sg) / length(xv) + 1
  lab <- rep(1L, nrow(frame_ss))
  for (j in seq_along(xv)) {
    x <- frame_ss[[xv[j]]]
    cuts <- sort(min(x) + sg[((j - 1) * (H - 1) + 1):(j * (H - 1))] * (max(x) - min(x)))
    lab <- pmax(lab, findInterval(x, cuts) + 1L)
  }
  lab
}
run_ga <- function(targets, L, seed = 1234) {
  frame_ss <- data.frame(ID = frame_data$ID,
                         setNames(frame_data[, targets, drop = FALSE],
                                  paste0("X", seq_along(targets))),
                         target_frame(targets), domainvalue = 1)
  set.seed(seed)
  t0 <- Sys.time()
  sugg <- prepareSuggestion(frame_ss, nStrata = L)
  time_sugg <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  set.seed(seed)
  t0 <- Sys.time()
  sol <- optimStrata(method = "continuous", framesamp = frame_ss,
                     errors = make_errors(length(targets)), nStrata = L,
                     suggestions = sugg, mut_chance = ga_mut_chance,
                     mut_factor = ga_mut_factor, iter = ga_iter, pops = ga_pops,
                     writeFiles = FALSE, showPlot = FALSE)
  list(frame_ss = frame_ss, sugg = sugg, time_sugg = time_sugg,
       labels = sol$framenew$LABEL[match(frame_data$ID, sol$framenew$ID)],
       time = as.numeric(difftime(Sys.time(), t0, units = "secs")),
       n_native = sum(sol$aggr_strata$SOLUZ))       # full precision
}
result_row <- function(scenario, method, strat_var, L, ev, time, targets, n_native = NA) {
  cvs <- setNames(rep(NA_real_, 4), paste0("CV_", all_vars))
  if (!is.null(ev)) cvs[paste0("CV_", targets)] <- 100 * ev$cv
  data.frame(scenario = scenario, method = method, strat_var = strat_var, L = L,
             L_eff = if (is.null(ev)) NA else ev$L_eff, n_native = n_native,
             n_real = if (is.null(ev)) NA else ev$n_real,          # full precision
             n_int  = if (is.null(ev)) NA else ev$n_int,
             n_min2 = if (is.null(ev)) NA else ev$n_min2,
             time_sec = round(time, 1), t(cvs),
             max_cv = if (is.null(ev)) NA else 100 * max(ev$cv),
             constraints_ok = if (is.null(ev)) NA else all(ev$cv <= target_cv + 1e-9),
             row.names = NULL)
}

#' # Section 5.4: main run
#'
#' GA (with suggested solutions) on the targets of each scenario; Kozak,
#' stratifyR and stratbr (n = 1000) on each target variable.

#+ main_run
if (compute_main) {
  t_start <- Sys.time()
  rows <- list(); ga_labels <- list()
  for (sc in names(scenarios)) {
    targets <- scenarios[[sc]]; target_cv <- scenario_cv[[sc]]
    for (L in L_grid) {
      cat(sc, "- H =", L, "\n")
      ga <- run_ga(targets, L)
      ga_labels[[paste(sc, L)]] <- ga$labels
      for (w in 1:2)
        rows[[length(rows) + 1]] <- result_row(sc, c("Seed kmeans1d", "Seed univariate")[w],
          paste(targets, collapse = "+"), L,
          eval_full(seed_labels(ga$frame_ss, ga$sugg, w), targets), ga$time_sugg, targets)
      rows[[length(rows) + 1]] <- result_row(sc, "GA", paste(targets, collapse = "+"), L,
        eval_full(ga$labels, targets), ga$time, targets, n_native = ga$n_native)
      for (m in uni_methods) for (v in targets) {
        b <- get_boundaries(m, v, L)
        ev <- if (is.null(b$breaks)) NULL else
          eval_full(strata_from_breaks(frame_data[[v]], b$breaks), targets)
        rows[[length(rows) + 1]] <- result_row(sc, m, v, L, ev, b$time, targets)
      }
    }
  }
  results <- do.call(rbind, rows)
  saveRDS(list(results = results, ga_labels = ga_labels, provenance = provenance,
               boundaries_cache = boundaries_cache,
               time_min = as.numeric(difftime(Sys.time(), t_start, units = "mins")),
               date = Sys.time(), session = sessionInfo()), file_main)
}
main <- readRDS(file_main)
results <- main$results
results$scenario <- factor(as.character(results$scenario), levels = names(scenarios))
cat("Main run computed on", format(main$date), "in", round(main$time_min, 1), "minutes\n")
str(main$provenance)    # NULL for results computed before this script

#' # stratbr with the nominal sample size set to the final one
#'
#' Nominal n = smallest sample size of the univariate methods (n = 1000) in
#' the same scenario and H, at least 2H; the tables report the better of the
#' two runs of stratbr.

#+ stratbr_n
best_n1000 <- results %>% filter(method %in% uni_methods, !is.na(n_int)) %>%
  group_by(scenario, L, method) %>% slice_min(n_int, n = 1, with_ties = FALSE) %>% ungroup()
best_uni_n1000 <- best_n1000 %>% group_by(scenario, L) %>%
  summarise(best_univariate = min(n_int), .groups = "drop")
if (compute_stratbr_n) {
  t_start <- Sys.time()
  rows <- list()
  for (sc in names(scenarios)) {
    targets <- scenarios[[sc]]; target_cv <- scenario_cv[[sc]]
    for (L in L_grid) {
      v <- best_n1000$strat_var[best_n1000$scenario == sc & best_n1000$L == L &
                                  best_n1000$method == "stratbr"]
      n_nom <- max(2 * L, best_uni_n1000$best_univariate[best_uni_n1000$scenario == sc &
                                                           best_uni_n1000$L == L])
      b <- get_boundaries("stratbr", v, L, n_nominal = n_nom)
      ev <- if (is.null(b$breaks)) NULL else
        eval_full(strata_from_breaks(frame_data[[v]], b$breaks), targets)
      r <- result_row(sc, "stratbr", v, L, ev, b$time, targets); r$n_nominal <- n_nom
      rows[[length(rows) + 1]] <- r
    }
  }
  saveRDS(list(sbn = do.call(rbind, rows), provenance = provenance,
               time_min = as.numeric(difftime(Sys.time(), t_start, units = "mins")),
               date = Sys.time(), session = sessionInfo()), file_sbn)
}
sbn <- readRDS(file_sbn)$sbn
sbn$scenario <- factor(as.character(sbn$scenario), levels = names(scenarios))
results_tab <- bind_rows(
  results %>% mutate(n_nominal = ifelse(method == "stratbr", 1000, NA_real_)), sbn)
as.data.frame(sbn %>% select(scenario, L, strat_var, n_nominal, n_int, max_cv, time_sec))

#' # Tables 3 and 4, Figures 4 and 5

#+ tables
ga_res <- results %>% filter(method == "GA") %>% select(scenario, L, n_GA = n_int)
best <- results_tab %>% filter(method %in% uni_methods, !is.na(n_int)) %>%
  group_by(scenario, L, method) %>% slice_min(n_int, n = 1, with_ties = FALSE) %>%
  ungroup() %>% select(scenario, L, method, var_best = strat_var, n_best = n_int, n_nominal)
comparison <- best %>% left_join(ga_res, by = c("scenario", "L")) %>%
  mutate(excess_pct = round(100 * (n_best - n_GA) / n_GA, 1)) %>% arrange(scenario, L, method)
table3 <- best %>% group_by(scenario, L) %>% summarise(best_univariate = min(n_best), .groups = "drop") %>%
  left_join(ga_res, by = c("scenario", "L")) %>% mutate(ratio = round(best_univariate / n_GA, 2))
as.data.frame(table3)
table4 <- best %>%
  mutate(cell = paste0(n_best, " (", var_best, ")",
                       ifelse(!is.na(n_nominal) & n_nominal != 1000, "*", ""))) %>%
  select(scenario, L, method, cell) %>% pivot_wider(names_from = method, values_from = cell) %>%
  left_join(table3 %>% select(scenario, L, GA = n_GA, ratio), by = c("scenario", "L")) %>%
  select(scenario, L, Kozak, stratifyR, stratbr, GA, ratio)
as.data.frame(table4)    # *: stratbr with nominal n = final n

#+ figure4, fig.width = 12, fig.height = 3.6
pal <- c("GA (SamplingStrata)" = "#1f4e79", "Kozak (best target)" = "#c55a11",
         "stratifyR (best target)" = "#548235", "stratbr (best target)" = "#7f6000")
f4 <- bind_rows(ga_res %>% transmute(scenario, L, method = "GA (SamplingStrata)", n = n_GA),
                comparison %>% transmute(scenario, L, method = paste0(method, " (best target)"),
                                         n = n_best)) %>%
  mutate(panel = factor(scenario_lab[as.character(scenario)], levels = scenario_lab),
         method = factor(method, levels = names(pal)))
p4 <- ggplot(f4, aes(x = L, y = n, colour = method, shape = method)) +
  geom_line(linewidth = 0.8) + geom_point(size = 2) +
  scale_colour_manual(values = pal) + scale_shape_manual(values = c(16, 15, 17, 18)) +
  scale_y_log10(breaks = c(30, 40, 50, 70, 100, 150, 200, 300, 500, 700, 1000, 1500)) +
  scale_x_continuous(breaks = L_grid) +
  facet_wrap(~ panel, nrow = 1, scales = "free_y") +
  labs(x = "Number of strata H", y = "Integer sample size n (log scale)",
       colour = NULL, shape = NULL) +
  theme_bw() + theme(legend.position = "bottom")
p4
ggsave(file.path(fig_dir, "scenarios_full_info.png"), p4, width = 12, height = 3.6, dpi = 200)

#+ figure5, fig.width = 9, fig.height = 6
pal_m <- c("Kozak" = "#c55a11", "stratifyR" = "#548235", "stratbr" = "#7f6000")
f5 <- comparison %>%
  mutate(panel = factor(scenario_lab[as.character(scenario)], levels = scenario_lab),
         method = factor(method, levels = names(pal_m)),
         lab = ifelse(scenario == names(scenarios)[4], sprintf("%.0f", excess_pct), NA))
p5 <- ggplot(f5, aes(x = factor(L), y = excess_pct, fill = method)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_text(aes(label = lab, group = method, vjust = ifelse(excess_pct >= 0, -0.4, 1.3)),
            position = position_dodge(width = 0.8), size = 2.8, na.rm = TRUE) +
  geom_hline(yintercept = 0, colour = "grey40") +
  scale_fill_manual(values = pal_m) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.1))) +
  facet_wrap(~ panel, scales = "free_y") +
  labs(x = "Number of strata H", y = "Excess over the GA (%)", fill = NULL) +
  theme_bw() + theme(legend.position = "bottom")
p5
ggsave(file.path(fig_dir, "excess_over_GA.png"), p5, width = 9, height = 6, dpi = 200)

#' # Numbers quoted in Sections 5.2 and 5.4

#+ numbers
sc_names <- names(scenarios)
used <- bind_rows(results_tab %>% filter(method == "GA"),
                  results_tab %>% semi_join(best, by = c("scenario", "L", "method",
                                                         "strat_var" = "var_best", "n_nominal")))
cat("Largest CV (%), scenarios 1-3:", round(range(used$max_cv[used$scenario %in% sc_names[1:3]]), 2),
    "- scenario 4:", round(range(used$max_cv[used$scenario == sc_names[4]]), 2),
    "- all constraints met:", all(used$constraints_ok), "\n")
print(used %>% filter(L_eff != L) %>% select(scenario, method, L, L_eff))
print(used %>% filter(scenario == sc_names[4], L == 20) %>%
        select(method, n_int, strata_at_minimum_2 = n_min2))
ga_rows <- results %>% filter(method == "GA")
cat("GA: continuous common evaluation minus optimStrata() sample size:",
    round(range(ga_rows$n_real - ga_rows$n_native), 2), "\n")
cat("Integer minus continuous sample size (designs reported), maximum:",
    round(max(used$n_int - used$n_real), 1), "\n")
km <- results %>% filter(method == "Seed kmeans1d") %>% select(scenario, L, n_kmeans = n_int) %>%
  left_join(ga_res, by = c("scenario", "L")) %>%
  mutate(reduction_pct = round(100 * (n_kmeans - n_GA) / n_kmeans, 1))
as.data.frame(km)
as.data.frame(results %>% filter(scenario == sc_names[4], method == "Seed univariate") %>%
                select(L, n_int))
as.data.frame(comparison %>% filter(scenario == sc_names[4]) %>% select(L, method, excess_pct))
as.data.frame(results %>% filter(method == "Kozak", strat_var == rule_var) %>%
                select(scenario, L, n_rule = n_int))
as.data.frame(results %>% filter(method %in% c("GA", uni_methods)) %>% group_by(method) %>%
                summarise(min_min = round(min(time_sec) / 60, 1), max_min = round(max(time_sec) / 60, 1)))
cat("Main run:", round(main$time_min), "minutes; stratbr with n = final n:",
    round(readRDS(file_sbn)$time_min), "minutes\n")

#' # Section 5.5: replications (Table 5, Figure 6)
#'
#' GA and Kozak (best target variable of the main run), seeds 1001, ...,
#' 1000 + n_rep. Saved after every replication; an interrupted computation is
#' resumed from the first missing replication.

#+ replications
kozak_best_var <- function(sc, L)
  best_n1000$strat_var[best_n1000$scenario == sc & best_n1000$L == L &
                         best_n1000$method == "Kozak"]
reps <- if (file.exists(file_rep)) readRDS(file_rep)$reps else NULL
if (compute_replications) {
  for (r in setdiff(seq_len(n_rep), unique(reps$rep))) {
    seed <- 1000 + r
    cat("Replication", r, "-", format(Sys.time(), "%H:%M"), "\n")
    boundaries_cache <- list()
    rows <- list()
    for (sc in names(scenarios)) {
      targets <- scenarios[[sc]]; target_cv <- scenario_cv[[sc]]
      for (L in L_grid) {
        ga <- run_ga(targets, L, seed = seed)
        rows[[length(rows) + 1]] <- result_row(sc, "GA", paste(targets, collapse = "+"), L,
          eval_full(ga$labels, targets), ga$time, targets, n_native = ga$n_native)
        v <- kozak_best_var(sc, L)
        b <- get_boundaries("Kozak", v, L, seed = seed)
        rows[[length(rows) + 1]] <- result_row(sc, "Kozak", v, L,
          eval_full(strata_from_breaks(frame_data[[v]], b$breaks), targets), b$time, targets)
      }
    }
    rows <- do.call(rbind, rows); rows$rep <- r; rows$seed <- seed
    reps <- rbind(reps, rows)
    saveRDS(list(reps = reps, provenance = provenance, date = Sys.time(),
                 session = sessionInfo()), file_rep)
  }
}
reps$scenario <- factor(as.character(reps$scenario), levels = names(scenarios))
cat("Replications:", length(unique(reps$rep)), "\n")
table5 <- reps %>% group_by(scenario, L, method) %>%
  summarise(mean = round(mean(n_int), 1), sd = round(sd(n_int), 1),
            cv_pct = round(100 * sd(n_int) / mean(n_int), 1),
            min = min(n_int), max = max(n_int), .groups = "drop")
as.data.frame(table5)
## Comparison between the two distributions: the seed does not link a run of
## the GA to a run of the Kozak algorithm, so every run of the GA is compared
## with every run of the Kozak algorithm (20 x 20 = 400 pairs)
all_pairs <- reps %>% group_by(scenario, L) %>%
  summarise(ga = list(n_int[method == "GA"]), kz = list(n_int[method == "Kozak"]),
            .groups = "drop") %>%
  rowwise() %>%
  mutate(ratio_min = round(min(kz) / max(ga), 2),       # Kozak / GA over all pairs
         ratio_max = round(max(kz) / min(ga), 2),
         GA_smaller_pct = round(100 * mean(outer(ga, kz, "<")), 1),
         tie_pct = round(100 * mean(outer(ga, kz, "==")), 1),
         best_GA = min(ga), best_Kozak = min(kz)) %>%
  ungroup() %>% select(-ga, -kz)
as.data.frame(all_pairs)
as.data.frame(table5 %>% select(scenario, L, method, mean) %>%
                pivot_wider(names_from = method, values_from = mean) %>%
                mutate(GA_over_Kozak_pct = round(100 * (GA / Kozak - 1))))
g <- reps %>% filter(method == "GA")
cat("GA runs with fewer than H strata:", sum(g$L_eff < g$L), "of", nrow(g),
    "- largest shortfall:", max(g$L - g$L_eff), "\n")
cat("GA, continuous minus optimStrata() sample size:", round(range(g$n_real - g$n_native), 2),
    "- integer minus continuous, maximum:", round(max(g$n_int - g$n_real), 1), "\n")
## the Kozak boundaries are computed once for the scenarios that share the
## target variable and the target CV: their time is counted once
first_run <- !(reps$method == "Kozak" &
                 duplicated(data.frame(reps$method, reps$strat_var, reps$L, reps$seed,
                                       scenario_cv[as.character(reps$scenario)])))
cat("Runs of the Kozak algorithm:", sum(first_run & reps$method == "Kozak"),
    "- computing time of the replications (hours):",
    round(sum(reps$time_sec[first_run]) / 3600, 1), "\n")

#+ figure6, fig.width = 9, fig.height = 7
pal6 <- c("GA" = "#1f4e79", "Kozak" = "#c55a11")
lab6 <- c("GA" = "GA (SamplingStrata)", "Kozak" = "Kozak (stratification)")
f6 <- reps %>% mutate(panel = factor(scenario_lab[as.character(scenario)], levels = scenario_lab),
                      H = factor(L))
p6 <- ggplot(f6, aes(x = H, y = n_int, colour = method, fill = method)) +
  geom_boxplot(position = position_dodge(width = 0.8), width = 0.7, alpha = 0.25,
               outlier.shape = NA, linewidth = 0.6) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8, seed = 1),
             size = 1.1, alpha = 0.7) +
  scale_colour_manual(values = pal6, labels = lab6) +
  scale_fill_manual(values = pal6, labels = lab6) +
  scale_y_log10() + facet_wrap(~ panel, nrow = 2, scales = "free_y") +
  labs(x = "Number of strata H", y = "Integer sample size n (log scale)",
       colour = NULL, fill = NULL) +
  theme_bw(base_size = 13) + theme(legend.position = "bottom")
p6
ggsave(file.path(fig_dir, "replications_boxplot.png"), p6, width = 9, height = 7, dpi = 300)

#' # Session information

#+ session
sessionInfo()
