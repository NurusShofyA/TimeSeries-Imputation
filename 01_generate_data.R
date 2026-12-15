#============================ PARAMETER SETTINGS================================#
setwd("C:\\Users\\Dell\\Downloads\\simulasi_imputasi")
OUT_DIR  <- "data"
PATTERNS <- c("stasioner", "nonstasioner", "seasonal", "trend")
LENGTHS  <- c(96, 480, 1920) # 3 Tipe panjang deret waktu
PROPS    <- c(0.10, 0.30)    # 2 Proporsi missingness
R_REP    <- 100          
BASE_SEED <- 20261201

PHI     <- 0.6           # koefisien AR(1) -> memastikan datanya statsioner
SIGMA_E <- 1             # SD white noise
BURN    <- 200           # burn-in AR(1) yang dibuang
S       <- 12            # periode musiman

# Varians AR(1) untuk data stasioner: sigma_e^2 / (1 - phi^2) = 1.5625 -> SD = 1.25
VAR_U <- SIGMA_E^2 / (1 - PHI^2)
SD_U  <- sqrt(VAR_U)

# Amplitudo musiman dipilih agar var(A*sin) = A^2/2 = var(u)
A_SEAS <- sqrt(2 * VAR_U)

# Kekuatan trend: total kenaikan sepanjang seri = DELTA x SD noise
DELTA <- 5

dir.create(OUT_DIR, showWarnings = FALSE)

#============================ FUNGSI PEMBANGKITAN 4 JENIS DATA ================================#
# Generate data awalnya -> AR(1)
gen_ar1 <- function(n) {
  as.numeric(arima.sim(model = list(ar = PHI), n = n,
                       n.start = BURN, sd = SIGMA_E))
}

gen_series <- function(pattern, n) {
  t <- seq_len(n)
  u <- gen_ar1(n)
  switch(pattern,
    stasioner    = u,                                   # AR(1) -> Stasioner
    nonstasioner = cumsum(u),                           # ARIMA(1,1,0) -> non stasioner
    seasonal     = A_SEAS * sin(2 * pi * t / S) + u,    # musiman deterministik + AR(1) -> seasonal
    trend        = DELTA * SD_U * (t / n) + u,          # trend deterministik (waktu terskala) + AR(1) -> trend
    stop("pola tidak dikenal")
  )
}

#============================ FUNGSI PENENTUAN MISSING VALUES ================================#
gen_masks <- function(n, props) {
  perm <- sample(2:(n - 1))
  sapply(props, function(p) {
    k <- round(p * n)
    m <- integer(n)
    m[perm[seq_len(k)]] <- 1L
    m
  })
}

#============================ LOOP PEMBANGKITAN DATA ================================#
for (i in seq_along(PATTERNS)) {
  for (j in seq_along(LENGTHS)) {
    pat <- PATTERNS[i]
    n <- LENGTHS[j]
    out <- vector("list", R_REP)
    for (r in seq_len(R_REP)) {
      set.seed(BASE_SEED + i * 1e6 + j * 1e4 + r) # hanya set.seed biasa
      y <- gen_series(pat, n)  # generate data time series
      M <- gen_masks(n, PROPS) # generate label missing
      out[[r]] <- data.frame(rep = r, t = seq_len(n), y = y,
                             m10 = M[, 1], m30 = M[, 2])
    }
    df <- do.call(rbind, out)

    # Pemeriksaan label missing sudah nested dan data awal akhir masih ada
    stopifnot(all(df$m10 <= df$m30))                       # bersarang
    stopifnot(all(df$m30[df$t %in% c(1, n)] == 0))         # tepi teramati

    f <- file.path(OUT_DIR, sprintf("sim_%s_n%d.csv", pat, n))
    write.csv(df, f, row.names = FALSE)
    cat(sprintf("%-13s n=%4d -> %s | prop missing: %.3f / %.3f\n",
                pat, n, f, mean(df$m10), mean(df$m30)))
  }
}