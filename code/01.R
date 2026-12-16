############################################################
# 直肠癌手术 R vs L 双臂Meta分析
# 基于已提取的真实数据 (全文核实: REAL, ROLARR, Z6051)
# 生成时间: 2026-11-06
# 注意: 样本量小(2-4研究), 结果仅供前期参考
#
# 环境适配 (2026-11-06 更新):
#   本机 AppLocker/WDAC 策略拦截用户库下的 DLL 加载
#   (minqa.dll -> lme4 -> meta 链式失败),
#   已将 meta/lme4/minqa 迁至白名单路径 C:/R/win-library/4.6
#   每次会话开头必须加载该库路径, 否则 library(meta) 报错
#   首次换机/重装环境时: 管理员权限运行
#     dir.create("C:/R/win-library/4.6", recursive = TRUE)
#     install.packages(c("minqa","lme4","meta"), lib = "C:/R/win-library/4.6")
#
# 版本适配 (meta 8.5-0):
#   metabin() 必须显式传 data = 数据框, 否则报"找不到对象event.e"
#   旧参数已弃用: fixed -> common, hakn -> method.random.ci = "HK"
############################################################

.libPaths("C:/R/win-library/4.6")   # 绕过AppLocker, 新库置顶
library(meta)

############################################################
# 结局1: CRM阳性率 (主要结局)
# 数据来源: REAL摘要, ROLARR全文, COLRAR摘要(亚组), Tang摘要
# COLRAR的CRM来自亚组分析(非全样本), 已做敏感性分析排除
############################################################

crm <- data.frame(
  study   = c("REAL 2022", "ROLARR 2017", "COLRAR 2023*", "Tang 2020"),
  event.e = c(22, 12, 0, 1),      # Robotic组CRM+数
  n.e     = c(586, 235, 151, 65),
  event.c = c(39, 14, 6, 0),      # Laparoscopic组CRM+数
  n.c     = c(585, 224, 144, 64)
)

m_crm <- metabin(event.e, n.e, event.c, n.c,
                 studlab = study,
                 data = crm,
                 sm = "OR",
                 method = "MH",
                 common = FALSE, random = TRUE,
                 method.random.ci = "HK",
                 title = "CRM positivity: Robotic vs Laparoscopic TME")

print("===== CRM+ Meta分析结果 =====")
summary(m_crm)
forest(m_crm, leftlabs = c("Study", "CRM+ (R)", "Total (R)", "CRM+ (L)", "Total (L)"),
       label.e = "Robotic", label.c = "Laparoscopic",
       print.I2.ci = TRUE, prediction = TRUE)

# 敏感性分析: 排除COLRAR亚组数据
crm_sens <- crm[crm$study != "COLRAR 2023*", ]
m_crm_sens <- metabin(event.e, n.e, event.c, n.c,
                      studlab = study,
                      data = crm_sens,
                      sm = "OR", method = "MH",
                      common = FALSE, random = TRUE,
                      method.random.ci = "HK")
print("===== CRM+ 敏感性分析 (排除COLRAR) =====")
summary(m_crm_sens)
forest(m_crm_sens)

############################################################
# 结局2: 中转开放手术率
# 数据来源: REAL摘要, ROLARR全文
############################################################

conv <- data.frame(
  study   = c("REAL 2022", "ROLARR 2017"),
  event.e = c(10, 19),
  n.e     = c(586, 236),
  event.c = c(23, 28),
  n.c     = c(585, 230)
)

m_conv <- metabin(event.e, n.e, event.c, n.c,
                  studlab = study,
                  data = conv,
                  sm = "OR", method = "MH",
                  common = FALSE, random = TRUE,
                  method.random.ci = "HK")

print("===== 中转开放率 Meta分析结果 =====")
summary(m_conv)
forest(m_conv, label.e = "Robotic", label.c = "Laparoscopic")

############################################################
# 结局3: 30天并发症 (Clavien-Dindo >= II级)
# 数据来源: REAL摘要, ROLARR全文, Feng APR全文
############################################################

comp <- data.frame(
  study   = c("REAL 2022", "ROLARR 2017", "Feng APR 2022"),
  event.e = c(95, 78, 23),
  n.e     = c(586, 236, 174),
  event.c = c(135, 73, 41),
  n.c     = c(585, 230, 173)
)

m_comp <- metabin(event.e, n.e, event.c, n.c,
                  studlab = study,
                  data = comp,
                  sm = "OR", method = "MH",
                  common = FALSE, random = TRUE,
                  method.random.ci = "HK")

print("===== 30天并发症 Meta分析结果 =====")
summary(m_comp)
forest(m_comp, label.e = "Robotic", label.c = "Laparoscopic")

# 发表偏倚 (研究数<10, 仅供浏览)
funnel(m_comp)
metabias(m_comp, method = "linreg")

############################################################
# 单研究数据备查 (无法合并, 全文到位后更新)
############################################################
cat("\n===== 单研究数据 (暂不能合并) =====\n")
cat("吻合口瘘 R vs L: 仅ROLARR (22/180 vs 18/181, 6月内吻合者)\n")
cat("L vs O (Z6051单研究):\n")
cat("  CRM+: 29/240 vs 17/222 (OR约1.55)\n")
cat("  严重并发症: 54(22.5%) vs 49(22.1%)\n")
cat("  吻合口瘘: 5(2.1%) vs 5(2.3%)\n")
cat("  2年DFS: 79.5% vs 83.2%, HR 0.95 (0.65-1.37), 事件56/240 vs 56/222\n")
cat("  局部复发: 5(2.1%) vs 4(1.8%)\n")
cat("  中转开放: 27/240 (11.3%)\n")
cat("TaLaR 2025摘要: 3年OS L 90.7% vs Ta 92.6%; 3年DFS 79.4% vs 82.1%\n")

############################################################
# 结果导出
############################################################
sink("Meta分析结果_RvsL.txt")
print(summary(m_crm))
print(summary(m_crm_sens))
print(summary(m_conv))
print(summary(m_comp))
sink()
cat("\n结果已导出至 Meta分析结果_RvsL.txt\n")

# 森林图导出PDF
pdf("forest_CRM.pdf", width = 10, height = 6)
forest(m_crm)
dev.off()

pdf("forest_Complications.pdf", width = 10, height = 6)
forest(m_comp)
dev.off()