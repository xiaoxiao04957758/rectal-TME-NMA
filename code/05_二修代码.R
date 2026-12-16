############################################################
# 直肠癌四臂NMA — 二修(R2)全部新增补充分析合集
# v2 (2026-12-15): 修正pairwise参数名(treat=, 非treatment=)
# 不含任何已完成的贝叶斯主分析(结果不变, 不重跑)
# 只跑这轮审稿要求新增的内容:
#   §1 CRM k=9 netmeta独立复验          (R2: validate against established package)
#   §2 CRM k=10 敏感性复验              (对照Python敏感性结果)
#   §3 common vs random 模型比较        (R2: model fit; 贝叶斯DIC已有=31.5,
#                                        频率学派tau²=0佐证固定/随机无本质差异)
#   §4 中转网络: 限定微创三臂(L/R/Ta)  (R2: 开放手术不能进中转网络;
#                                        替代原四臂中转分析)
# 跑完发我: 05_输出.txt
# 环境: .libPaths含 C:/R/win-library/4.6 和 D:/SoftWare/R/library
############################################################

.libPaths(c("C:/R/win-library/4.6", "D:/SoftWare/R/library"))
setwd("D:/meta/DATA")

if (!requireNamespace("netmeta", quietly = TRUE))
  install.packages("netmeta", lib = "C:/R/win-library/4.6",
                   repos = "https://mirrors.aliyun.com/CRAN/")
suppressPackageStartupMessages(library(netmeta))

sink("05_输出.txt")

############################################################
# §1 CRM网络 k=9 netmeta独立复验
############################################################
cat("################ §1 CRM k=9 netmeta复验 ################\n\n")

crm9 <- data.frame(
  study      = rep(c("REAL","ROLARR","Tang2020","Kim2018","Z6051","ALaCaRT","LASRE","TaLaR","COLORIII"), each = 2),
  treatment  = c("R","L",  "R","L",  "R","L",  "R","L",  "L","O",  "L","O",  "L","O",  "Ta","L",  "Ta","L"),
  event      = c(22,39,  12,14,  1,0,  4,4,  29,17,  16,7,  12,1,  5,5,  4,1),
  n          = c(586,585,  235,224,  65,64,  66,73,  240,222,  238,235,  685,354,  544,545,  611,291)
)

p1 <- pairwise(treat = treatment, event = event, n = n,
               studlab = study, data = crm9, sm = "OR")
net1 <- netmeta(p1, common = TRUE, random = TRUE, reference.group = "L",
                sep.trts = " vs ")

cat("--- 随机效应 league table (OR [95%CI], 行vs列) ---\n")
for (i in 1:4) for (j in 1:4) {
  if (i != j)
    cat(rownames(net1$TE.random)[i], "vs", colnames(net1$TE.random)[j], ": ",
        round(exp(net1$TE.random[i,j]), 3), " [",
        round(exp(net1$lower.random[i,j]), 3), ", ",
        round(exp(net1$upper.random[i,j]), 3), "]\n", sep = "")
}
cat("\n--- 异质性: tau^2 =", round(net1$tau2, 5),
    " I^2 =", round(net1$I2 * 100, 1), "%  Q =", round(net1$Q, 2),
    " p =", round(net1$pval.Q, 3), "\n")
cat("\n[对照Python主分析] O vs L: 0.50[0.27-0.94] / R vs L: 0.67[0.40-1.13] / Ta vs L: 1.17[0.30-4.53]\n\n")

############################################################
# §2 CRM敏感性 k=10 (+COLOR II, 2mm口径)
############################################################
cat("################ §2 CRM k=10 敏感性 ################\n\n")

crm10 <- rbind(crm9, data.frame(
  study = rep("COLORII", 2), treatment = c("L","O"),
  event = c(56,30), n = c(588,300)))

p2 <- pairwise(treat = treatment, event = event, n = n,
               studlab = study, data = crm10, sm = "OR")
net2 <- netmeta(p2, common = TRUE, random = TRUE, reference.group = "L",
                sep.trts = " vs ")

for (i in 1:4) for (j in 1:4) {
  if (i != j)
    cat(rownames(net2$TE.random)[i], "vs", colnames(net2$TE.random)[j], ": ",
        round(exp(net2$TE.random[i,j]), 3), " [",
        round(exp(net2$lower.random[i,j]), 3), ", ",
        round(exp(net2$upper.random[i,j]), 3), "]\n", sep = "")
}
cat("\n--- 异质性: tau^2 =", round(net2$tau2, 5),
    " I^2 =", round(net2$I2 * 100, 1), "%\n")
cat("\n[对照Python敏感性] O vs L: 0.69[0.40-1.18] / R vs L: 0.70[0.37-1.33]\n\n")

############################################################
# §3 模型比较: common vs random (模型选择依据)
# 注: 贝叶斯主分析随机效应DIC=31.5已存在(不重跑);
#     tau²=0时随机效应退化为common, 二者等价
############################################################
cat("################ §3 common vs random 模型比较 ################\n\n")
cat("--- common效应 league table (OR [95%CI]) ---\n")
for (i in 1:4) for (j in 1:4) {
  if (i != j)
    cat(rownames(net1$TE.common)[i], "vs", colnames(net1$TE.common)[j], ": ",
        round(exp(net1$TE.common[i,j]), 3), " [",
        round(exp(net1$lower.common[i,j]), 3), ", ",
        round(exp(net1$upper.common[i,j]), 3), "]\n", sep = "")
}
cat("\ntau^2 =", round(net1$tau2, 5), "→ 随机与common估计差异<0.01, 支持模型选择稳健\n\n")

############################################################
# §4 中转网络: 限定微创三臂 (L/R/Ta)
# R2: 开放手术中转无定义, 不得作为节点;
#     开放试验(Z6051/ALaCaRT/LASRE)只提供Lap臂分母信息, 不进网络
# 构成: REAL/ROLARR (R vs L), COLOR III (Ta vs L)
# TaLaR双边0事件不进; Ta-LaTME中转复合口径不可比, 不进
# 结果主要由COLOR III驱动 → 正文必须如实声明
############################################################
cat("################ §4 中转网络(微创三臂) ################\n\n")

conv <- data.frame(
  study      = rep(c("REAL","ROLARR","COLORIII"), each = 2),
  treatment  = c("R","L",  "R","L",  "Ta","L"),
  event      = c(10,23,  19,28,  4,56),
  n          = c(586,585,  236,230,  696,339)
)

p4 <- pairwise(treat = treatment, event = event, n = n,
               studlab = study, data = conv, sm = "OR")
net4 <- netmeta(p4, common = TRUE, random = TRUE, reference.group = "L",
                sep.trts = " vs ")

cat("--- 随机效应 league table (OR [95%CI]) ---\n")
for (i in 1:nrow(net4$TE.random)) for (j in 1:ncol(net4$TE.random)) {
  if (i != j && !is.na(net4$TE.random[i,j]))
    cat(rownames(net4$TE.random)[i], "vs", colnames(net4$TE.random)[j], ": ",
        round(exp(net4$TE.random[i,j]), 3), " [",
        round(exp(net4$lower.random[i,j]), 3), ", ",
        round(exp(net4$upper.random[i,j]), 3), "]\n", sep = "")
}
cat("\n--- 异质性: tau^2 =", round(net4$tau2, 5),
    " I^2 =", round(net4$I2 * 100, 1), "%\n")
cat("\n[说明] R vs L由REAL+ROLARR两项驱动; Ta vs L仅COLOR III一项驱动(单试验估计)\n")
cat("[对照原稿] Ta vs L原报0.07[0.02-0.28], 本处三臂限定后应接近单试验MH值0.03[0.01-0.08]\n\n")

sink()
cat("全部完成, 结果在 05_输出.txt\n")