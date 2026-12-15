#=========================== PACKAGES =========================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2)
})

RES_DIR <- "results"
files <- list.files(RES_DIR, pattern = "^metrics_.*\\.csv$", full.names = TRUE)
all <- bind_rows(lapply(files, read.csv))

lvl_pat <- c("stasioner", "nonstasioner", "seasonal", "trend")
lvl_met <- c("LINEAR", "KALMAN", "RF", "XGB", "SAITS")
all <- all %>%
  mutate(pattern = factor(pattern, lvl_pat),
         method  = factor(method, intersect(lvl_met, unique(method))),
         n_lab   = factor(paste0("n = ", n), paste0("n = ", sort(unique(n)))),
         p_lab   = paste0(p, "%"))

#=========================== SUMMARY TABLE =====================================
summary_tab <- all %>%
  group_by(pattern, n, p, method) %>%
  summarise(R = n(),
            rmse_mean = mean(rmse), rmse_mcse = sd(rmse) / sqrt(R),
            mae_mean  = mean(mae),  mae_mcse  = sd(mae)  / sqrt(R),
            bias_mean = mean(bias), bias_mcse = sd(bias) / sqrt(R),
            acf_mean  = mean(acf_err), acf_mcse = sd(acf_err) / sqrt(R),
            time_mean = mean(time_sec),
            n_fail    = sum(fail), .groups = "drop") %>%
  arrange(pattern, n, p, rmse_mean)
write.csv(summary_tab, file.path(RES_DIR, "summary_table.csv"), row.names = FALSE)

# rmse relatif terhadap hasil linear interpolation
rel <- all %>%
  select(pattern, n, n_lab, p, p_lab, rep, method, rmse) %>%
  group_by(pattern, n, p, rep) %>%
  mutate(rel_rmse = rmse / rmse[method == "LINEAR"]) %>%
  ungroup() %>% filter(method != "LINEAR")

#=========================== FRIEDMAN TEST =====================================
library(tibble)
library(stats)
main3 <- intersect(c("LINEAR","KALMAN", "RF", "XGB", "SAITS", "BRITS"),
                   unique(as.character(all$method)))
fr <- all %>% filter(method %in% main3) %>%
  group_by(pattern, n, p) %>%
  group_modify(~{
    w <- .x %>% select(rep, method, rmse) %>%
      pivot_wider(names_from = method, values_from = rmse) %>% na.omit()
    mm <- intersect(main3, names(w))
    if (nrow(w) < 3 || length(mm) < 2) return(tibble(stat = NA, p_value = NA))
    ft <- friedman.test(as.matrix(w[, mm]))
    ranks <- colMeans(t(apply(as.matrix(w[, mm]), 1, rank)))
    bind_cols(tibble(stat = unname(ft$statistic), p_value = ft$p.value,
                     best = names(which.min(ranks))),
              as_tibble_row(setNames(as.list(ranks), paste0("rank_", names(ranks)))))
  }) %>% ungroup()
write.csv(fr, file.path(RES_DIR, "friedman_tests.csv"), row.names = FALSE)

#=========================== VISUALISASI ====================================
g1 <- ggplot(all, aes(x = p_lab, y = rmse, fill = method)) +
  geom_boxplot(outlier.size = 0.4) +
  facet_grid(pattern ~ n_lab, scales = "free_y") +
  labs(x = "Proporsi missing", y = "RMSE (titik missing)", fill = "Metode") +
  theme_bw()
ggsave(file.path(RES_DIR, "plot_rmse.png"), g1, width = 10, height = 9, dpi = 200)

g2 <- rel %>% group_by(pattern, n_lab, p_lab, method) %>%
  summarise(m = mean(rel_rmse), se = sd(rel_rmse) / sqrt(n()), .groups = "drop") %>%
  ggplot(aes(x = p_lab, y = m, colour = method, group = method)) +
  geom_hline(yintercept = 1, linetype = 2) +
  geom_point(position = position_dodge(0.3)) +
  geom_errorbar(aes(ymin = m - 2 * se, ymax = m + 2 * se), width = 0.2,
                position = position_dodge(0.3)) +
  facet_grid(pattern ~ n_lab, scales = "free_y") +
  labs(x = "Proporsi missing", y = "RMSE relatif terhadap interpolasi linear",
       colour = "Metode", caption = "< 1 = lebih baik dari interpolasi linear; galat = ±2 MCSE") +
  theme_bw()
ggsave(file.path(RES_DIR, "plot_relrmse.png"), g2, width = 10, height = 9, dpi = 200)

#=========================== ANOVA TEST ========================================
fit <- aov(log(rmse) ~ method * pattern * factor(n) * factor(p),
           data = filter(all, method %in% main3))
print(summary(fit))
