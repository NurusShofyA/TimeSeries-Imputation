#================================== PACKAGE ====================================#
# install.packages(c("imputeTS", "xgboost", "future", "future.apply", "reticulate"))
suppressPackageStartupMessages({
  library(imputeTS)
  library(xgboost)
  library(future.apply)
  library(reticulate)
})

#================================== SETTING ====================================#
setwd("C:\\Users\\Dell\\Downloads\\simulasi_imputasi")
DATA_DIR <- "data"
RES_DIR  <- "results"

# Disamakan dengan yang disetting pada generate data
PATTERNS <- c("stasioner", "nonstasioner", "seasonal", "trend")
LENGTHS  <- c(96, 480, 1920)
PROPS    <- c(10, 30)
S        <- 12
BASE_SEED <- 20261212          # SAMA dengan skrip RF (posisi pseudo-missing identik)

# Tuning
N_TUNE         <- 5            # replikasi untuk tuning per skenario (sama dengan RF)
PSEUDO_FRAC    <- 0.10         # proporsi nilai teramati yang disembunyikan (sama dengan RF)
N_TRIALS       <- 30           # jumlah percobaan Optuna per skenario
XGB_MAXIT_TUNE <- 3            # iterasi imputasi saat tuning (lebih sedikit agar cepat)
XGB_MAXIT      <- 5            # iterasi imputasi final (sama dengan RF)

dir.create(RES_DIR, showWarnings = FALSE)

#============================ TUNING ENV (OPTUNA) =============================#
PY_ENV <- "r-optuna"
if (!virtualenv_exists(PY_ENV)) {
  virtualenv_create(PY_ENV)
  py_install(c("optuna", "pandas"), envname = PY_ENV)
}
use_virtualenv(PY_ENV, required = TRUE)
optuna <- import("optuna")
optuna$logging$set_verbosity(optuna$logging$WARNING)   # sembunyikan log per trial

#=========================== METRIK EVALUASI ==================================#
acf_vec <- function(x, lag.max = 12) acf(x, lag.max = lag.max, plot = FALSE)$acf[-1]
eval_metrics <- function(truth, imp, miss, pattern) {
  e <- imp[miss] - truth[miss]
  tr <- truth; im <- imp
  if (pattern == "nonstasioner") { tr <- diff(tr); im <- diff(im) }
  c(rmse = sqrt(mean(e^2)), mae = mean(abs(e)), bias = mean(e),
    acf_err = mean(abs(acf_vec(im) - acf_vec(tr))))
}

impute_linear <- function(x) as.numeric(na_interpolation(x, option = "linear"))

#========================== FEATURE AS PREDICTORS =============================#
build_features <- function(x, K) {
  n <- length(x)
  xp <- c(rep(x[1], K), x, rep(x[n], K))
  idx <- seq_len(n) + K
  lags  <- sapply(1:K, function(k) xp[idx - k])
  leads <- sapply(1:K, function(k) xp[idx + k])
  colnames(lags)  <- paste0("lag", 1:K)
  colnames(leads) <- paste0("lead", 1:K)
  t <- seq_len(n)
  cbind(lags, leads, time = t,
        sin_s = sin(2 * pi * t / S), cos_s = cos(2 * pi * t / S))   # matriks
}

impute_xgb <- function(x, par, maxit = XGB_MAXIT, nthread = 1) {
  miss <- is.na(x)
  xi <- impute_linear(x)                 # inisialisasi
  prev_diff <- Inf
  params <- list(objective = "reg:squarederror",
                 eta = par$eta, max_depth = as.integer(par$max_depth),
                 subsample = par$subsample, colsample_bytree = par$colsample_bytree,
                 min_child_weight = par$min_child_weight, lambda = par$lambda,
                 nthread = as.integer(nthread))
  for (it in seq_len(maxit)) {
    X <- build_features(xi, as.integer(par$K))
    dtr <- xgb.DMatrix(X[!miss, , drop = FALSE], label = xi[!miss])
    set.seed(it)                         # subsample & colsample reprodusibel
    fit <- xgb.train(params = params, data = dtr,
                     nrounds = as.integer(par$nrounds), verbose = 0)
    pred <- predict(fit, xgb.DMatrix(X[miss, , drop = FALSE]))
    # kriteria berhenti ala missForest: berhenti saat perubahan relatif naik
    diff <- sum((pred - xi[miss])^2) / sum(pred^2)
    if (diff > prev_diff) break
    xi[miss] <- pred
    prev_diff <- diff
  }
  xi
}

# Pseudo missing for tuning
make_pseudo <- function(x, frac, seed) {
  set.seed(seed)
  n <- length(x)
  cand <- which(!is.na(x))
  cand <- cand[cand > 1 & cand < n]
  k <- max(1, round(frac * length(cand)))
  pos <- cand[sample.int(length(cand), k)]
  xp <- x; xp[pos] <- NA
  list(x = xp, pos = pos, truth = x[pos])
}

# Tuning XGB using Optuna
tune_xgb <- function(df, mcol, cell_seed) {
  reps_t <- sort(unique(df$rep))[seq_len(N_TUNE)]
  tasks <- lapply(reps_t, function(r) {
    d <- df[df$rep == r, ]
    x <- d$y; x[d[[mcol]] == 1] <- NA        # nilai asli di titik missing dibuang
    make_pseudo(x, PSEUDO_FRAC, cell_seed + r)
  })

  # Ruang pencarian parameter
  objective <- function(trial) {
    par <- list(
      K                = trial$suggest_categorical("K", list(6L, 12L, 24L)),
      eta              = trial$suggest_float("eta", 0.01, 0.3, log = TRUE),
      max_depth        = trial$suggest_int("max_depth", 2L, 8L),
      nrounds          = trial$suggest_int("nrounds", 50L, 500L, step = 50L),
      subsample        = trial$suggest_float("subsample", 0.5, 1.0),
      colsample_bytree = trial$suggest_float("colsample_bytree", 0.5, 1.0),
      min_child_weight = trial$suggest_float("min_child_weight", 1, 20, log = TRUE),
      lambda           = trial$suggest_float("lambda", 1e-3, 10, log = TRUE)
    )
    rm <- sapply(tasks, function(tk) {
      imp <- tryCatch(impute_xgb(tk$x, par, maxit = XGB_MAXIT_TUNE,
                                 nthread = N_WORKERS),
                      error = function(e) NULL)
      if (is.null(imp)) return(NA_real_)
      sqrt(mean((imp[tk$pos] - tk$truth)^2))
    })
    v <- mean(rm, na.rm = TRUE)
    if (!is.finite(v)) v <- 1e10           # trial gagal -> nilai sangat buruk
    v
  }

  sampler <- optuna$samplers$TPESampler(seed = as.integer(cell_seed %% 2^31))
  study <- optuna$create_study(direction = "minimize", sampler = sampler)
  study$optimize(objective, n_trials = as.integer(N_TRIALS))

  trials <- tryCatch(as.data.frame(study$trials_dataframe()),
                     error = function(e) data.frame())
  list(best = study$best_params, best_value = study$best_value, trials = trials)
}

#=========================== IMPUTATION ==================================#
plan(multisession, workers = N_WORKERS)

for (i in seq_along(PATTERNS)) for (j in seq_along(LENGTHS)) {
  pat <- PATTERNS[i]; n <- LENGTHS[j]
  df <- read.csv(file.path(DATA_DIR, sprintf("sim_%s_n%d.csv", pat, n)))
  reps <- sort(unique(df$rep))
  for (p in PROPS) {
    tag   <- sprintf("%s_n%d_p%d", pat, n, p)
    out_f <- file.path(RES_DIR, sprintf("metrics_%s_XGB.csv", tag))
    if (file.exists(out_f)) { cat("lewati (sudah ada):", out_f, "\n"); next }
    mcol <- paste0("m", p)

    #Tuning Optuna
    best_f <- file.path(RES_DIR, sprintf("xgb_best_%s.csv", tag))
    if (file.exists(best_f)) {
      best <- read.csv(best_f, stringsAsFactors = FALSE)
    } else {
      cell_seed <- BASE_SEED + i * 1e6 + j * 1e4 + p * 100   # sama dengan RF
      t_tune <- system.time(tn <- tune_xgb(df, mcol, cell_seed))[["elapsed"]]
      if (nrow(tn$trials) > 0)
        write.csv(tn$trials, file.path(RES_DIR, sprintf("xgb_trials_%s.csv", tag)),
                  row.names = FALSE)
      best <- data.frame(pattern = pat, n = n, p = p,
                         as.data.frame(tn$best),
                         rmse_pseudo = tn$best_value,
                         tune_time_sec = t_tune)
      write.csv(best, best_f, row.names = FALSE)
    }
    par <- list(K = best$K, eta = best$eta, max_depth = best$max_depth,
                nrounds = best$nrounds, subsample = best$subsample,
                colsample_bytree = best$colsample_bytree,
                min_child_weight = best$min_child_weight, lambda = best$lambda)
    tune_rep <- best$tune_time_sec / length(reps)   # biaya tuning per replikasi
    cat(sprintf("%-13s n=%4d p=%d%% | XGB optimal: K=%d, eta=%.3f, depth=%d, nrounds=%d (RMSE pseudo=%.3f)\n",
                pat, n, p, as.integer(par$K), par$eta, as.integer(par$max_depth),
                as.integer(par$nrounds), best$rmse_pseudo))

    # Imputasi 100 replikasi dengan parameter optimal yang SAMA
    t0 <- Sys.time()
    res <- future_lapply(reps, function(r) {
      d <- df[df$rep == r, ]
      y <- d$y; m <- d[[mcol]] == 1
      x <- y; x[m] <- NA
      fail <- 0L
      tm <- system.time({
        imp <- tryCatch(impute_xgb(x, par, maxit = XGB_MAXIT, nthread = 1),
                        error = function(e) NULL)
      })[["elapsed"]]
      if (is.null(imp) || any(!is.finite(imp))) {
        fail <- 1L                      # gagal: dicatat, diisi interpolasi linear
        imp <- impute_linear(x)
      }
      mt <- eval_metrics(y, imp, m, pat)
      data.frame(pattern = pat, n = n, p = p, rep = r, method = "XGB",
                 rmse = mt[["rmse"]], mae = mt[["mae"]], bias = mt[["bias"]],
                 acf_err = mt[["acf_err"]], time_sec = tm, tune_sec = tune_rep,
                 fail = fail)
    }, future.seed = TRUE, future.packages = c("imputeTS", "xgboost"))
    res <- do.call(rbind, res)
    write.csv(res, out_f, row.names = FALSE)
    cat(sprintf("%-13s n=%4d p=%d%% selesai (%.1f menit) | gagal: %d | RMSE rata-rata = %.3f\n",
                pat, n, p, as.numeric(difftime(Sys.time(), t0, units = "mins")),
                sum(res$fail), mean(res$rmse)))
  }
}

best_files <- list.files(RES_DIR, pattern = "^xgb_best_.*\\.csv$", full.names = TRUE)
best_files <- best_files[!grepl("xgb_best_all", best_files)]
if (length(best_files) > 0) {
  rekap <- do.call(rbind, lapply(best_files, read.csv))
  write.csv(rekap, file.path(RES_DIR, "xgb_best_all.csv"), row.names = FALSE)
  print(rekap)
}