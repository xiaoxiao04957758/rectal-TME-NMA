############################################################
# 直肠癌四臂Meta贝叶斯NMA (gemtc) — CRM阳性率为主结局
# v4 (2026-11-07): k=5终版 — 排除COLRAR/Tang(全文无法获取,
#   全文复筛阶段排除); 贝叶斯dbin用原始整数计数(无需0.5校正)
# 环境: JAGS 4.3.2 + rjags 4-16 + R包库 C:/R/win-library/4.6
############################################################

.libPaths("C:/R/win-library/4.6")

# ---------- 0. 依赖自检 ----------
need <- c("gemtc", "rjags", "coda")
for (p in need) {
  if (!requireNamespace(p, quietly = TRUE))
    install.packages(p, lib = "C:/R/win-library/4.6",
                     repos = "https://cloud.r-project.org")
  suppressPackageStartupMessages(library(p, character.only = TRUE))
}
cat("== 依赖加载成功 ==\n")

# ---------- 1. 数据 (手臂级二项, 整数计数, k=5) ----------
data.ab <- data.frame(
  study      = rep(c("REAL","ROLARR","Z6051","ALaCaRT","TaLaR"), each = 2),
  treatment  = c("R","L",  "R","L",  "L","O",  "L","O",  "Ta","L"),
  responders = c(22,39,  12,14,  29,17,  16,7,  5,5),
  sampleSize = c(586,585,  235,224,  240,222,  238,235,  544,545)
)
treatments <- data.frame(
  id          = c("L","R","O","Ta"),
  description = c("Laparoscopic","Robotic","Open","Transanal")
)

network <- mtc.network(data.ab = data.ab, treatments = treatments)
print(summary(network))

# ---------- 2. 主分析: 随机效应一致性模型 ----------
model <- mtc.model(network, type = "consistency",
                   likelihood = "binom", link = "logit",
                   linearModel = "random", n.chain = 3)
set.seed(20261106)
results <- mtc.run(model, n.adapt = 20000, n.iter = 50000, thin = 10)

sink("gemtc_CRM_主分析_k5.txt")
cat("===== PSRF收敛诊断 (各应<1.05) =====\n")
print(coda::gelman.diag(as.mcmc.list(results), multivariate = FALSE))
cat("\n===== 相对效应 (logit OR尺度) =====\n")
print(summary(results))
cat("\n===== 秩概率 (-1 = CRM越低越好) =====\n")
rp <- rank.probability(results, preferredDirection = -1)
print(rp)
sink()

rel <- relative.effect(results, t1 = "L", t2 = c("R","O","Ta"))
pdf("gemtc_CRM_相对效应密度图_k5.pdf", width = 10, height = 7)
plot(rel, use.description = TRUE)
dev.off()

pdf("gemtc_CRM_秩概率_k5.pdf", width = 8, height = 6)
plot(rp, use.description = TRUE)
dev.off()

saveRDS(results, "gemtc_CRM_results_k5.rds")
cat("主分析完成\n")

# ---------- 3. 敏感性: +COLOR II (CRM 2mm口径) ----------
data.ab.s <- rbind(data.ab, data.frame(
  study = rep("COLOR II", 2), treatment = c("L","O"),
  responders = c(56,30), sampleSize = c(588,300)))
network.s <- mtc.network(data.ab = data.ab.s, treatments = treatments)
model.s <- mtc.model(network.s, type = "consistency",
                     likelihood = "binom", link = "logit",
                     linearModel = "random", n.chain = 3)
set.seed(20261107)
results.s <- mtc.run(model.s, n.adapt = 20000, n.iter = 50000, thin = 10)

sink("gemtc_CRM_敏感性_k5.txt")
cat("===== PSRF =====\n")
print(coda::gelman.diag(as.mcmc.list(results.s), multivariate = FALSE))
cat("\n===== 相对效应 =====\n")
print(summary(results.s))
cat("\n===== 秩概率 =====\n")
rp.s <- rank.probability(results.s, preferredDirection = -1)
print(rp.s)
sink()
saveRDS(results.s, "gemtc_CRM_敏感性_results_k5.rds")
cat("全部完成\n")