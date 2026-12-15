#================================== PACKAGES ====================================#
# install.packages(c("imputeTS", "forecast", "ranger", "future", "future.apply"))
suppressPackageStartupMessages({
  library(imputeTS)
  library(forecast)
  library(ranger)
  library(future.apply)
})

#========================== SETTING AWAL ====================================#
setwd("C:\\Users\\Dell\\Downloads\\simulasi_imputasi")
DATA_DIR <- "data" # Directiry penyimpanan data hasil generate
RES_DIR  <- "results"

# Disamakan dengan yang disetting pada generate data
PATTERNS <- c("stasioner", "nonstasioner", "seasonal", "trend")
LENGTHS  <- c(96, 480, 1920)
PROPS    <- c(10, 30)
S        <- 12
BASE_SEED <- 20261212

# Random Forest - imputasi final
RF_NTREE  <- 200     # jumlah pohon final (bukan parameter tuning; makin banyak makin stabil)
RF_MAXIT  <- 5       # iterasi maksimum (gaya missForest)

# Random Forest - tuning
N_TUNE        <- 5      # jumlah replikasi yang dipakai untuk tuning per skenario
PSEUDO_FRAC   <- 0.10   # proporsi nilai teramati yang disembunyikan sementara
RF_NTREE_TUNE <- 100    # pohon lebih sedikit saat tuning agar cepat
RF_GRID <- expand.grid(
  K         = c(6, 12, 24),                     # jumlah lag & lead (0,5 / 1 / 2 siklus musiman)
  mtry_rule = c("sqrt", "third", "twothird"),   # proporsi fitur yang dicoba tiap split
  min_node  = c(5, 10),                         # ukuran minimum simpul daun
  stringsAsFactors = FALSE
)                                               # 3 x 3 x 2 = 18 kombinasi

dir.create(RES_DIR, showWarnings = FALSE)

#=========================== METRIK EVALUASI ==================================#
# Fungsi hitung ACF
acf_vec <- function(x, lag.max = 12) acf(x, lag.max = lag.max, plot = FALSE)$acf[-1]

# RMSE, MAE, Bias, ACF Error 
eval_metrics <- function(truth, imp, miss, pattern) {
  e <- imp[miss] - truth[miss]
  tr <- truth
  im <- imp
  if (pattern == "nonstasioner") { 
    tr <- diff(tr)
    im <- diff(im)
    }
  c(rmse = sqrt(mean(e^2)), mae = mean(abs(e)), bias = mean(e), acf_err = mean(abs(acf_vec(im) - acf_vec(tr))))
}

#======================= LINEAR INTERPOLATION FUNCTION ========================#
impute_linear <- function(x) as.numeric(na_interpolation(x, option = "linear"))

#======================== KALMAN SMOOTHING FUNCTION ===========================#
impute_kalman <- function(x) {
  xt <- ts(x, frequency = S)
  as.numeric(na_kalman(xt, model = "auto.arima", smooth = TRUE)) # Deret waktu dengan auto.arima
}

#=========================== RANDOM FOREST ====================================#
# Building feature to act as predictors
build_features <- function(x, K) {
  n <- length(x)
  xp <- c(rep(x[1], K), x, rep(x[n], K))
  idx <- seq_len(n) + K
  lags  <- sapply(1:K, function(k) xp[idx - k])
  leads <- sapply(1:K, function(k) xp[idx + k])
  colnames(lags)  <- paste0("lag", 1:K)
  colnames(leads) <- paste0("lead", 1:K)
  t <- seq_len(n)
  data.frame(lags, leads, time = t,
             sin_s = sin(2 * pi * t / S), cos_s = cos(2 * pi * t / S))
}

# mtry dihitung dari jumlah fitur (2K + 3), sehingga aturan yang sama
# tetap bermakna untuk K berbeda
mtry_from_rule <- function(rule, p_feat) {
  m <- switch(rule,
              sqrt     = floor(sqrt(p_feat)),   # default ranger
              third    = floor(p_feat / 3),     # default randomForest (regresi)
              twothird = floor(2 * p_feat / 3))
  max(1, m)
}

impute_rf <- function(x, K = 12, mtry_rule = "sqrt", min_node = 5,
                      ntree = RF_NTREE, maxit = RF_MAXIT) {
  miss <- is.na(x)
  mtry <- mtry_from_rule(mtry_rule, 2 * K + 3)
  xi <- impute_linear(x)                 # inisialisasi
  prev_diff <- Inf
  for (it in seq_len(maxit)) {
    X <- build_features(xi, K)
    train <- cbind(y = xi[!miss], X[!miss, , drop = FALSE])
    fit <- ranger(y ~ ., data = train, num.trees = ntree, mtry = mtry,
                  min.node.size = min_node, num.threads = 1, seed = it)
    pred <- predict(fit, data = X[miss, , drop = FALSE])$predictions
    # kriteria berhenti ala missForest: berhenti saat perubahan relatif naik
    diff <- sum((pred - xi[miss])^2) / sum(pred^2)
    if (diff > prev_diff) break
    xi[miss] <- pred
    prev_diff <- diff
  }
  xi
}

# Tuning RF -> building pseudo missing so that there will be no data leakage
make_pseudo <- function(x, frac, seed) {
  set.seed(seed)
  n <- length(x)
  cand <- which(!is.na(x))
  cand <- cand[cand > 1 & cand < n]
  k <- max(1, round(frac * length(cand)))
  pos <- cand[sample.int(length(cand), k)]   # sample.int: aman walau cand 1 elemen
  xp <- x; xp[pos] <- NA
  list(x = xp, pos = pos, truth = x[pos])
}

tune_rf <- function(df, mcol, cell_seed) {
  reps_t <- sort(unique(df$rep))[seq_len(N_TUNE)]
  # siapkan seri tuning: missing asli + pseudo-missing
  tasks <- lapply(reps_t, function(r) {
    d <- df[df$rep == r, ]
    x <- d$y; x[d[[mcol]] == 1] <- NA        # nilai asli di titik missing dibuang
    make_pseudo(x, PSEUDO_FRAC, cell_seed + r)
  })
  # evaluasi setiap kombinasi grid (paralel antar kombinasi)
  scores <- future_sapply(seq_len(nrow(RF_GRID)), function(g) {
    gp <- RF_GRID[g, ]
    rm <- sapply(tasks, function(tk) {
      imp <- tryCatch(
        impute_rf(tk$x, K = gp$K, mtry_rule = gp$mtry_rule,
                  min_node = gp$min_node, ntree = RF_NTREE_TUNE, maxit = RF_MAXIT),
        error = function(e) NULL)
      if (is.null(imp)) return(NA_real_)
      sqrt(mean((imp[tk$pos] - tk$truth)^2))
    })
    mean(rm, na.rm = TRUE)
  }, future.seed = TRUE, future.packages = c("imputeTS", "ranger"))
  cbind(RF_GRID, rmse_pseudo = scores)
}

# Tuning dilakukan untuk masing-masing skenario data -> param optimal/each skenario dipakai untuk semua replikasi
run_one <- function(y, m, meta, rf_par, tune_sec) {
  x <- y; x[m == 1] <- NA
  miss <- m == 1
  methods <- list(
    LINEAR = impute_linear,
    KALMAN = impute_kalman,
    RF     = function(z) impute_rf(z, K = rf_par$K, mtry_rule = rf_par$mtry_rule,
                                   min_node = rf_par$min_node,
                                   ntree = RF_NTREE, maxit = RF_MAXIT)
  )
  res <- lapply(names(methods), function(nm) {
    fail <- 0L
    tm <- system.time({
      imp <- tryCatch(methods[[nm]](x), error = function(e) NULL)
    })[["elapsed"]]
    if (is.null(imp) || any(!is.finite(imp))) {
      # gagal fit: dicatat, lalu diisi interpolasi linear agar tidak hilang
      fail <- 1L
      imp <- impute_linear(x)
    }
    mt <- eval_metrics(y, imp, miss, as.character(meta$pattern))
    data.frame(meta, method = nm, rmse = mt[["rmse"]], mae = mt[["mae"]],
               bias = mt[["bias"]], acf_err = mt[["acf_err"]],
               time_sec = tm,
               tune_sec = if (nm == "RF") tune_sec else 0,
               fail = fail)
  })
  do.call(rbind, res)
}

#=========================== IMPUTATION PROCESS ===============================#
for (i in seq_along(PATTERNS)) for (j in seq_along(LENGTHS)) {
  pat <- PATTERNS[i]; n <- LENGTHS[j]
  df <- read.csv(file.path(DATA_DIR, sprintf("sim_%s_n%d.csv", pat, n)))
  reps <- sort(unique(df$rep))
  for (p in PROPS) {
    tag   <- sprintf("%s_n%d_p%d", pat, n, p)
    out_f <- file.path(RES_DIR, sprintf("metrics_%s_RKAL.csv", tag))
    if (file.exists(out_f)) { cat("lewati (sudah ada):", out_f, "\n"); next }
    mcol <- paste0("m", p)

    # Tuning RF (sekali per skenario; dipakai ulang jika sudah ada)
    tune_f <- file.path(RES_DIR, sprintf("rf_tuning_%s.csv", tag))
    if (file.exists(tune_f)) {
      tune_tab <- read.csv(tune_f, stringsAsFactors = FALSE)
    } else {
      t_tune <- system.time(
        tune_tab <- tune_rf(df, mcol, cell_seed = BASE_SEED + i * 1e6 + j * 1e4 + p * 100)
      )[["elapsed"]]
      tune_tab$tune_time_sec <- t_tune
      write.csv(tune_tab, tune_f, row.names = FALSE)
    }
    best <- tune_tab[which.min(tune_tab$rmse_pseudo), ]
    write.csv(cbind(pattern = pat, n = n, p = p, best),
              file.path(RES_DIR, sprintf("rf_best_%s.csv", tag)), row.names = FALSE)
    rf_par   <- list(K = best$K, mtry_rule = best$mtry_rule, min_node = best$min_node)
    tune_rep <- best$tune_time_sec / length(reps)   # biaya tuning per replikasi
    cat(sprintf("%-13s n=%4d p=%d%% | RF optimal: K=%d, mtry=%s, min_node=%d (RMSE pseudo=%.3f)\n",
                pat, n, p, rf_par$K, rf_par$mtry_rule, rf_par$min_node, best$rmse_pseudo))

    # Imputasi 100 replikasi dengan parameter optimal yang SAMA
    t0 <- Sys.time()
    res <- future_lapply(reps, function(r) {
      d <- df[df$rep == r, ]
      run_one(d$y, d[[mcol]],
              data.frame(pattern = pat, n = n, p = p, rep = r),
              rf_par = rf_par, tune_sec = tune_rep)
    }, future.seed = TRUE, future.packages = c("imputeTS", "forecast", "ranger"))
    res <- do.call(rbind, res)
    write.csv(res, out_f, row.names = FALSE)
    cat(sprintf("%-13s n=%4d p=%d%% selesai (%.1f menit) | gagal: %s\n",
                pat, n, p, as.numeric(difftime(Sys.time(), t0, units = "mins")),
                paste(tapply(res$fail, res$method, sum), collapse = "/")))
  }
}

## ---- Rekap parameter optimal semua skenario --------------------------------
best_files <- list.files(RES_DIR, pattern = "^rf_best_.*\\.csv$", full.names = TRUE)
if (length(best_files) > 0) {
  rekap <- do.call(rbind, lapply(best_files, read.csv))
  write.csv(rekap, file.path(RES_DIR, "rf_best_all.csv"), row.names = FALSE)
  print(rekap[, c("pattern", "n", "p", "K", "mtry_rule", "min_node", "rmse_pseudo")])
}