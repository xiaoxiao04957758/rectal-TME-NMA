############################################################
# 06d_RDS转CSV_手动版.R — 不依赖rank.probability/gelman.diag封装
# 秩概率和PSRF全部手动算, 逐段打印进度, 哪步出问题一眼看到
############################################################
.libPaths(c("C:/R/win-library/4.6", "D:/SoftWare/R/library"))
setwd("D:/meta/DATA")

targets <- c("gemtc_CRM_results_k9.rds", "gemtc_CRM_敏感性_results_k10.rds")

for (f in targets) {
  if (!file.exists(f)) { cat("不存在:", f, "\n"); next }
  cat("\n处理:", f, "\n")
  results <- readRDS(f)
  tag <- sub("\\.rds$", "", f)

  # ---- 采样: 逐链取矩阵, 按列交集绑 (不碰as.matrix(mcmc.list)) ----
  chains <- lapply(results$samples, as.matrix)          # 每条链单独转, 安全
  common <- Reduce(intersect, lapply(chains, colnames))
  cat("  各链维度:", paste(sapply(chains, dim, simplify = TRUE)[2,], collapse = " x "), "  交集列:", paste(common, collapse = ", "), "\n")
  samples <- do.call(rbind, lapply(chains, function(m) m[, common, drop = FALSE]))

  # ---- 1. 参数摘要 ----
  summ <- do.call(rbind, lapply(colnames(samples), function(nm) {
    x <- samples[, nm]
    is_d <- grepl("^d\\.", nm)
    data.frame(parameter = nm, mean = round(mean(x),5), sd = round(sd(x),5),
               q2.5 = round(unname(quantile(x,0.025)),5), q50 = round(median(x),5),
               q97.5 = round(unname(quantile(x,0.975)),5),
               OR_median = if(is_d) round(exp(median(x)),4) else NA,
               OR_q2.5 = if(is_d) round(exp(unname(quantile(x,0.025))),4) else NA,
               OR_q97.5 = if(is_d) round(exp(unname(quantile(x,0.975))),4) else NA,
               row.names = NULL)
  }))
  write.csv(summ, paste0(tag, "_参数摘要.csv"), row.names = FALSE)
  cat("  [1/4] 参数摘要 ✓\n")

  # ---- 2. 秩概率 (手动: 每行迭代内按 d 值排序, preferredDirection=-1=越小越好) ----
  d_cols <- grep("^d\\.", colnames(samples), value = TRUE)
  # 处理名: d.L.O → O; 对照 L 的 d=0
  trt_names <- c("L", sub("^d\\.L\\.", "", d_cols))
  dmat <- cbind(L = 0, samples[, d_cols])
  colnames(dmat) <- trt_names
  rk <- t(apply(dmat, 1, rank))           # 1=最好(最小)
  rp <- t(apply(rk, 2, function(x) round(table(factor(x, levels = 1:4)) / length(x), 4)))
  rp <- data.frame(treatment = rownames(rp), rp, row.names = NULL)
  colnames(rp)[2:5] <- paste0("Rank", 1:4, "_best_to_worst")
  write.csv(rp, paste0(tag, "_秩概率.csv"), row.names = FALSE)
  cat("  [2/4] 秩概率 ✓\n")

  # ---- 3. DIC (自动剥壳: 不管套了几层list/矩阵, 取第一个数值) ----
  dic_raw <- results$deviance$dic
  cat("  DIC槽位结构:\n"); print(str(dic_raw))
  get1 <- function(x) as.numeric(unlist(x))[1]
  dev <- get1(dic_raw$Dev.plus.pD); pD <- get1(dic_raw$pD); DIC <- get1(dic_raw$DIC)
  write.csv(data.frame(item = c("DIC_Dev.plus.pD","DIC_pD","DIC_DIC","residual_deviance_ratio"),
                       value = c(round(c(dev, pD, DIC),3),
                                 round(dev/(DIC - pD),4))),
            paste0(tag, "_DIC.csv"), row.names = FALSE)
  cat("  [3/4] DIC ✓\n")

  # ---- 4. PSRF (手动Gelman-Rubin) ----
  psrf <- do.call(rbind, lapply(common, function(nm) {
    x <- lapply(chains, function(m) m[, nm])
    m <- sapply(x, mean); v <- sapply(x, var); n <- sapply(x, length)
    W <- mean(v); B <- n[1] * var(m)
    V <- (n[1]-1)/n[1] * W + B/n[1]
    data.frame(parameter = nm, psrf = round(sqrt(V/W), 4), row.names = NULL)
  }))
  write.csv(psrf, paste0(tag, "_PSRF.csv"), row.names = FALSE)
  cat("  [4/4] PSRF ✓\n")
}
cat("\n== done: 8 CSV files exported ==\n")
