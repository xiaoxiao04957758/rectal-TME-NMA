############################################################
# 08_瘘统一分母敏感性.R — 二修新增: 瘘按"有吻合口者"统一分母 (k=6)
# REAL/Tang/Kim/TaLaR无法按吻合口者口径分离 → 不进本敏感性, 正文已说明
# 结果与主分析方向一致, 无比较达显著性
############################################################
.libPaths(c("C:/R/win-library/4.6", "D:/SoftWare/R/library"))
setwd("D:/meta/DATA")
library(netmeta)

leak6 <- data.frame(
  study     = rep(c("ROLARR","Z6051","ALaCaRT","LASRE","COLORIII","Ta-LaTME"), each = 2),
  treatment = c("R","L",  "L","O",  "L","O",  "L","O",  "Ta","L",  "Ta","L"),
  event     = c(22,18,  5,5,  7,8,  12,14,  68,27,  4,7),
  n         = c(180,181,  240,222,  238,235,  491,230,  689,333,  55,50)
)
p <- pairwise(treat = treatment, event = event, n = n,
              studlab = study, data = leak6, sm = "OR")
net <- netmeta(p, common = TRUE, random = TRUE, reference.group = "L")
sink("08_瘘敏感性输出.txt")
print(summary(net))
cat("\n--- 随机效应 league table (OR [95%CI]) ---\n")
for (i in 1:4) for (j in 1:4) {
  if (i != j && !is.na(net$TE.random[i,j]))
    cat(rownames(net$TE.random)[i], "vs", colnames(net$TE.random)[j], ": ",
        round(exp(net$TE.random[i,j]),3), " [", round(exp(net$lower.random[i,j]),3),
        ", ", round(exp(net$upper.random[i,j]),3), "]\n", sep = "")
}
cat("\n异质性: tau^2 =", round(net$tau2,4), " I^2 =", round(net$I2*100,1), "%\n")
sink()
cat("完成, 08_瘘敏感性输出.txt 已生成\n")
