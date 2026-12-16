############################################################
# 直肠癌四臂Meta贝叶斯NMA (gemtc) — CRM阳性率为主结局
# v6 (2026-11-08): k=9主分析 — 新增COLOR III (Ta边1→2项研究);
#   敏感性k=10 = +COLOR II (2mm口径) + COLOR III
#   排除: COLRAR×2/Feng APR(全文不可得); TaRo(仅会议摘要); Baik(试点)
#   贝叶斯dbin用原始整数计数(无需0.5校正)
# 环境: JAGS 4.3.2 + rjags 4-16 + R包库 C:/R/win-library/4.6
# 跑完发我: gemtc_CRM_主分析_k9.txt + gemtc_CRM_敏感性_k10.txt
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

# ---------- 1. 数据 (手臂级二项, 整数计数, k=9) ----------
# COLOR III: Ta 4/611 vs Lap 1/291 (CRM, 1mm口径)
data.ab <- data.frame(
  study      = rep(c("REAL","ROLARR","Tang2020","Kim2018","Z6051","ALaCaRT","LASRE","TaLaR","COLORIII"), each = 2),
  treatment  = c("R","L",  "R","L",  "R","L",  "R","L",  "L","O",  "L","O",  "L","O",  "Ta","L",  "Ta","L"),
  responders = c(22,39,  12,14,  1,0,  4,4,  29,17,  16,7,  12,1,  5,5,  4,1),
  sampleSize = c(586,585,  235,224,  65,64,  66,73,  240,222,  238,235,  685,354,  544,545,  611,291)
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
set.seed(20261108)
results <- mtc.run(model, n.adapt = 20000, n.iter = 50000, thin = 10)

sink("gemtc_CRM_主分析_k9.txt")
cat("===== PSRF收敛诊断 (各应<1.05) =====\n")
print(coda::gelman.diag(as.mcmc.list(results), multivariate = FALSE))
cat("\n===== 相对效应 (logit OR尺度) =====\n")
print(summary(results))
cat("\n===== 秩概率 (-1 = CRM越低越好) =====\n")
rp <- rank.probability(results, preferredDirection = -1)
print(rp)
sink()

rel <- relative.effect(results, t1 = "L", t2 = c("R","O","Ta"))
pdf("gemtc_CRM_相对效应密度图_k9.pdf", width = 10, height = 7)
plot(rel, use.description = TRUE)
dev.off()

pdf("gemtc_CRM_秩概率_k9.pdf", width = 8, height = 6)
plot(rp, use.description = TRUE)
dev.off()

saveRDS(results, "gemtc_CRM_results_k9.rds")
cat("主分析完成\n")

# ---------- 3. 敏感性: +COLOR II (k=10) ----------
data.ab.s <- rbind(data.ab, data.frame(
  study = rep("COLOR II", 2), treatment = c("L","O"),
  responders = c(56,30), sampleSize = c(588,300)))
network.s <- mtc.network(data.ab = data.ab.s, treatments = treatments)
model.s <- mtc.model(network.s, type = "consistency",
                     likelihood = "binom", link = "logit",
                     linearModel = "random", n.chain = 3)
set.seed(20261109)
results.s <- mtc.run(model.s, n.adapt = 20000, n.iter = 50000, thin = 10)

sink("gemtc_CRM_敏感性_k10.txt")
cat("===== PSRF =====\n")
print(coda::gelman.diag(as.mcmc.list(results.s), multivariate = FALSE))
cat("\n===== 相对效应 =====\n")
print(summary(results.s))
cat("\n===== 秩概率 =====\n")
rp.s <- rank.probability(results.s, preferredDirection = -1)
print(rp.s)
sink()
saveRDS(results.s, "gemtc_CRM_敏感性_results_k10.rds")
cat("全部完成\n")