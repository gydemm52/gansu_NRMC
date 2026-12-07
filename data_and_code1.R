# ===================part1=========================================

## ---------- 0. 环境准备 ----------
required_pkgs <- c("dplyr", "tidyr", "nnet", "car", "dunn.test", "writexl", "broom")
new_pkgs <- required_pkgs[!(required_pkgs %in% installed.packages()[, "Package"])]
if (length(new_pkgs)) install.packages(new_pkgs, repos = "https://cloud.r-project.org")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(nnet)
  library(car)
  library(dunn.test)
  library(writexl)
  library(broom)
})

base_path <- getwd()
out_file  <- file.path(base_path, "人才结构_四方法统计分析结果.xlsx")
cat("输出目录：", base_path, "\n")

## ---------- 1. 构建频数汇总数据（严格对应表2） ----------
hospitals    <- c("定西市中医院", "酒泉医院", "甘中附院", "中肿甘肃医院")
posts        <- c("医师", "医技")
age_levels   <- c("≤35岁", "35-45岁", "45-55岁", "＞55岁")
edu_levels   <- c("博士", "硕士", "本科", "大专", "中专")
title_levels <- c("正高", "副高", "中级", "初级")

## 等级赋值（用于 Kruskal-Wallis 与 Brown-Forsythe）
age_score   <- c("≤35岁" = 1, "35-45岁" = 2, "45-55岁" = 3, "＞55岁" = 4)
edu_score   <- c("中专" = 1, "大专" = 2, "本科" = 3, "硕士" = 4, "博士" = 5)
title_score <- c("初级" = 1, "中级" = 2, "副高" = 3, "正高" = 4)

## ---- 1.1 年龄 ----
age_freq <- c(
  # 医师（定西、酒泉、甘中、中肿）
  159, 71, 48, 17,    # 定西_医师
  266, 180, 125, 39,  # 酒泉_医师
  189, 234, 85, 11,   # 甘中_医师
  129, 111, 77, 34,   # 中肿_医师
  # 医技
  45, 24, 12, 3,      # 定西_医技
  100, 47, 36, 5,     # 酒泉_医技
  102, 62, 27, 8,     # 甘中_医技
  99, 44, 20, 4       # 中肿_医技
)
age_data <- tibble(
  维度 = "年龄",
  类别 = rep(age_levels, 8),
  医院 = rep(hospitals, each = 4, times = 2),
  岗位 = rep(posts, each = 16),
  频数 = age_freq
)

## ---- 1.2 学历（博士、硕士、本科、大专、中专）----
edu_freq <- c(
  # 医师
  0, 32, 235, 28, 0,    # 定西_医师
  0, 69, 531, 9, 1,     # 酒泉_医师
  33, 340, 145, 1, 0,   # 甘中_医师
  5, 230, 115, 1, 0,    # 中肿_医师
  # 医技
  0, 3, 59, 18, 4,      # 定西_医技
  0, 8, 155, 25, 0,     # 酒泉_医技
  2, 41, 150, 5, 1,     # 甘中_医技
  0, 40, 124, 3, 0      # 中肿_医技
)
edu_data <- tibble(
  维度 = "学历",
  类别 = rep(edu_levels, 8),
  医院 = rep(hospitals, each = 5, times = 2),
  岗位 = rep(posts, each = 20),
  频数 = edu_freq
)

## ---- 1.3 职称（正高、副高、中级、初级）----
title_freq <- c(
  # 医师
  11, 31, 93, 160,     # 定西_医师
  59, 123, 184, 244,   # 酒泉_医师
  44, 79, 272, 124,    # 甘中_医师
  75, 83, 106, 87,     # 中肿_医师
  # 医技
  3, 6, 33, 42,        # 定西_医技
  7, 23, 65, 93,       # 酒泉_医技
  9, 17, 72, 101,      # 甘中_医技
  8, 15, 57, 87        # 中肿_医技
)
title_data <- tibble(
  维度 = "职称",
  类别 = rep(title_levels, 8),
  医院 = rep(hospitals, each = 4, times = 2),
  岗位 = rep(posts, each = 16),
  频数 = title_freq
)

freq_all <- bind_rows(age_data, edu_data, title_data)
cat("频数汇总表构建完成，共", nrow(freq_all), "行\n")

## ---------- 2. 展开为个体水平数据（供 KW / BF / Logistic 使用）----------
individual_all <- freq_all %>%
  filter(频数 > 0) %>%
  uncount(频数) %>%
  mutate(
    等级得分 = case_when(
      维度 == "年龄" ~ age_score[类别],
      维度 == "学历" ~ edu_score[类别],
      维度 == "职称" ~ title_score[类别]
    )
  )
cat("个体水平数据展开完成，共", nrow(individual_all), "条记录\n")

## ---------- 3. 方法一：R×C 卡方 + 调整标准化残差 -----------
run_chisq_analysis <- function(df_freq_sub, dim_name, layer_name) {
  df_d <- df_freq_sub %>% filter(维度 == dim_name)
  if (nrow(df_d) == 0) return(NULL)
  
  tab_wide <- df_d %>%
    select(类别, 医院, 频数) %>%
    pivot_wider(names_from = 医院, values_from = 频数, values_fill = 0)
  mat <- as.matrix(tab_wide[, -1])
  rownames(mat) <- tab_wide$类别
  
  exp_mat <- suppressWarnings(chisq.test(mat)$expected)
  prop_below5 <- sum(exp_mat < 5) / length(exp_mat)
  
  if (prop_below5 > 0.20) {
    ft <- fisher.test(mat, simulate.p.value = TRUE, B = 20000)
    test_method <- "Fisher‑Freeman‑Halton 精确检验"
    chisq_val  <- NA_real_
    df_val     <- NA_integer_
    p_val      <- ft$p.value
    std_res    <- NULL
  } else {
    ct <- suppressWarnings(chisq.test(mat))
    test_method <- "Pearson χ² 检验"
    chisq_val  <- round(as.numeric(ct$statistic), 2)
    df_val     <- as.numeric(ct$parameter)
    p_val      <- ct$p.value
    std_res    <- ct$stdres
  }
  
  p_show <- dplyr::if_else(p_val < 0.001, "<0.001", sprintf("%.3f", p_val))
  
  sig_cells <- NULL
  if (!is.null(std_res)) {
    sig_df <- as.data.frame(as.table(std_res)) %>%
      dplyr::rename(类别 = Var1, 医院 = Var2, 调整标准化残差 = Freq) %>%
      dplyr::mutate(
        是否显著 = dplyr::if_else(abs(调整标准化残差) > 1.96, "是", "否"),
        偏离方向 = dplyr::if_else(调整标准化残差 > 1.96, "高于期望",
                              dplyr::if_else(调整标准化残差 < -1.96, "低于期望", "无显著偏离"))
      )
    sig_cells <- sig_df
  }
  
  summary_tb <- tibble(
    分层 = layer_name,
    维度 = dim_name,
    检验方法 = test_method,
    chisq_val = chisq_val,
    自由度 = df_val,
    P值文本 = p_show,
    P值原始 = p_val
  )
  
  list(
    summary = summary_tb,
    sig_cells = sig_cells
  )
}

# ---------- 4. Kruskal‑Wallis + Dunn‑Bonferroni（不变，直接保留） ----------
run_kw_analysis <- function(df_ind, dim_name, layer_name) {
  df_d <- df_ind %>% filter(维度 == dim_name)
  if (nrow(df_d) == 0) return(NULL)
  
  kw <- kruskal.test(等级得分 ~ 医院, data = df_d)
  p_val <- kw$p.value
  p_show <- ifelse(p_val < 0.001, "<0.001", sprintf("%.3f", p_val))
  
  summary_row <- tibble(
    分层 = layer_name, 维度 = dim_name,
    H统计量 = round(as.numeric(kw$statistic), 3),
    自由度 = as.numeric(kw$parameter),
    P值 = p_show, P值原始 = p_val
  )
  
  pair_result <- NULL
  if (p_val < 0.05) {
    dt <- dunn.test(df_d$等级得分, df_d$医院, method = "bonferroni",
                    kw = TRUE, table = FALSE)
    pair_result <- tibble(
      分层 = layer_name, 维度 = dim_name,
      对比组 = dt$comparisons,
      Z值 = round(dt$Z, 3),
      P值未校正 = round(dt$P, 4),
      P值Bonferroni = round(dt$P.adjusted, 4),
      是否显著 = ifelse(dt$P.adjusted < 0.05, "是", "否")
    )
  }
  list(summary = summary_row, pairwise = pair_result)
}

# ----------5. Brown‑Forsythe（不变） ----------
run_bf_analysis <- function(df_ind, dim_name, layer_name) {
  df_d <- df_ind %>% filter(维度 == dim_name)
  if (nrow(df_d) == 0) return(NULL)
  
  bf <- leveneTest(等级得分 ~ 医院, data = df_d, center = median)
  f_val <- bf$`F value`[1]
  p_val <- bf$`Pr(>F)`[1]
  p_show <- ifelse(p_val < 0.001, "<0.001", sprintf("%.3f", p_val))
  
  disp_stats <- df_d %>%
    group_by(医院) %>%
    summarise(
      样本量 = n(),
      等级中位数 = median(等级得分),
      等级方差 = round(var(等级得分), 3),
      等级标准差 = round(sd(等级得分), 3),
      四分位距IQR = round(IQR(等级得分), 3),
      .groups = "drop"
    ) %>%
    mutate(分层 = layer_name, 维度 = dim_name)
  
  list(
    summary = tibble(
      分层 = layer_name, 维度 = dim_name,
      F统计量 = round(f_val, 3),
      自由度1 = bf$Df[1], 自由度2 = bf$Df[2],
      P值 = p_show, P值原始 = p_val
    ),
    dispersion = disp_stats
  )
}

# ----------6. 多项logistic（不变） ----------
run_multinom_layer <- function(df_ind, dim_name, layer_name, ref_cat = NULL) {
  df_d <- df_ind %>% filter(维度 == dim_name)
  if (nrow(df_d) == 0) return(NULL)
  
  if (dim_name == "学历") {
    df_d <- df_d %>%
      mutate(类别_分析 = ifelse(类别 %in% c("大专", "中专"), "大专及以下", 类别))
    ref_cat <- "本科"
  } else {
    df_d <- df_d %>% mutate(类别_分析 = 类别)
    if (dim_name == "职称") ref_cat <- "中级"
    if (dim_name == "年龄") ref_cat <- "≤35岁"
  }
  
  df_d$类别_分析 <- factor(df_d$类别_分析)
  df_d$类别_分析 <- relevel(df_d$类别_分析, ref = ref_cat)
  df_d$医院 <- factor(df_d$医院, levels = hospitals)
  df_d$医院 <- relevel(df_d$医院, ref = "甘中附院")
  
  cat_counts <- table(df_d$类别_分析)
  if (any(cat_counts == 0)) {
    cat("  [警告]", layer_name, dim_name, "存在空类别，跳过多项Logistic\n")
    return(NULL)
  }
  
  fit <- multinom(类别_分析 ~ 医院, data = df_d, trace = FALSE)
  coef_mat <- summary(fit)$coefficients
  se_mat   <- summary(fit)$standard.errors
  z_mat    <- coef_mat / se_mat
  p_mat    <- 2 * (1 - pnorm(abs(z_mat)))
  
  rrr_mat     <- exp(coef_mat)
  ci_low_mat  <- exp(coef_mat - 1.96 * se_mat)
  ci_high_mat <- exp(coef_mat + 1.96 * se_mat)
  
  result_rows <- list()
  for (resp in rownames(coef_mat)) {
    for (pred in colnames(coef_mat)) {
      result_rows[[length(result_rows) + 1]] <- tibble(
        分层 = layer_name, 维度 = dim_name,
        结局类别 = resp, 参照类别 = ref_cat,
        自变量 = pred,
        系数 = round(coef_mat[resp, pred], 3),
        标准误 = round(se_mat[resp, pred], 3),
        Z值 = round(z_mat[resp, pred], 3),
        P值 = ifelse(p_mat[resp, pred] < 0.001, "<0.001",
                    sprintf("%.3f", p_mat[resp, pred])),
        RRR = round(rrr_mat[resp, pred], 3),
        CI下限 = round(ci_low_mat[resp, pred], 3),
        CI上限 = round(ci_high_mat[resp, pred], 3)
      )
    }
  }
  bind_rows(result_rows)
}

run_multinom_interaction <- function(df_ind, dim_name) {
  df_d <- df_ind %>% filter(维度 == dim_name)
  if (nrow(df_d) == 0) return(NULL)
  
  if (dim_name == "学历") {
    df_d <- df_d %>%
      mutate(类别_分析 = ifelse(类别 %in% c("大专", "中专"), "大专及以下", 类别))
    ref_cat <- "本科"
  } else {
    df_d <- df_d %>% mutate(类别_分析 = 类别)
    ref_cat <- if (dim_name == "职称") "中级" else "≤35岁"
  }
  
  df_d$类别_分析 <- factor(df_d$类别_分析)
  df_d$类别_分析 <- relevel(df_d$类别_分析, ref = ref_cat)
  df_d$医院 <- factor(df_d$医院, levels = hospitals)
  df_d$医院 <- relevel(df_d$医院, ref = "甘中附院")
  df_d$岗位 <- factor(df_d$岗位, levels = c("医技", "医师"))
  
  fit_full <- multinom(类别_分析 ~ 医院 * 岗位, data = df_d, trace = FALSE)
  fit_reduced <- multinom(类别_分析 ~ 医院 + 岗位, data = df_d, trace = FALSE)
  
  lrt_stat <- as.numeric(2 * (logLik(fit_full) - logLik(fit_reduced)))
  lrt_df   <- df.residual(fit_reduced) - df.residual(fit_full)
  interact_p <- pchisq(lrt_stat, lrt_df, lower.tail = FALSE)
  interact_p_show <- ifelse(interact_p < 0.001, "<0.001", sprintf("%.3f", interact_p))
  
  interaction_summary <- tibble(
    维度 = dim_name,
    检验 = "医院×岗位交互项（似然比检验）",
    似然比统计量 = round(lrt_stat, 2),
    自由度差 = lrt_df,
    P值 = interact_p_show, P值原始 = interact_p,
    结论 = ifelse(interact_p < 0.05,
                "交互显著：医院对人才构成的效应在医师/医技间存在差异",
                "交互不显著：医院效应在医师/医技间模式相近")
  )
  
  coef_mat <- summary(fit_full)$coefficients
  se_mat   <- summary(fit_full)$standard.errors
  z_mat    <- coef_mat / se_mat
  p_mat    <- 2 * (1 - pnorm(abs(z_mat)))
  
  interact_cols <- grep(":", colnames(coef_mat), value = TRUE)
  coef_rows <- list()
  if (length(interact_cols) > 0) {
    for (resp in rownames(coef_mat)) {
      for (pred in interact_cols) {
        coef_rows[[length(coef_rows) + 1]] <- tibble(
          维度 = dim_name,
          结局类别 = resp,
          交互项 = pred,
          系数 = round(coef_mat[resp, pred], 3),
          标准误 = round(se_mat[resp, pred], 3),
          Z值 = round(z_mat[resp, pred], 3),
          P值 = ifelse(p_mat[resp, pred] < 0.001, "<0.001",
                      sprintf("%.3f", p_mat[resp, pred])),
          RRR = round(exp(coef_mat[resp, pred]), 3),
          CI下限 = round(exp(coef_mat[resp, pred] - 1.96 * se_mat[resp, pred]), 3),
          CI上限 = round(exp(coef_mat[resp, pred] + 1.96 * se_mat[resp, pred]), 3)
        )
      }
    }
  }
  
  list(
    interaction_test = interaction_summary,
    interaction_coef = bind_rows(coef_rows)
  )
}

# ----------7. 分层循环（修复：res1$sig_cells，不是res1$residuals） ----------
layers <- list(
  "医师" = individual_all %>% filter(岗位 == "医师"),
  "医技" = individual_all %>% filter(岗位 == "医技"),
  "合计" = individual_all
)
dims <- c("年龄", "学历", "职称")

chisq_summary_all  <- list()
chisq_residual_all <- list()
kw_summary_all     <- list()
kw_pairwise_all    <- list()
bf_summary_all     <- list()
bf_dispersion_all  <- list()
multinom_layer_all <- list()

for (layer_name in names(layers)) {
  df_ind <- layers[[layer_name]]
  df_freq <- df_ind %>%
    group_by(维度, 类别, 医院) %>%
    summarise(频数 = n(), .groups = "drop")
  
  cat("\n===== 分层：", layer_name, "（样本量", nrow(df_ind), "）=====\n")
  for (d in dims) {
    cat("  分析维度：", d, "\n")
    # 方法一 卡方
    res1 <- run_chisq_analysis(df_freq, d, layer_name)
    if (!is.null(res1)) {
      chisq_summary_all[[length(chisq_summary_all) + 1]]  <- res1$summary
      if (!is.null(res1$sig_cells)) {
        res1$sig_cells$分层 <- layer_name
        chisq_residual_all[[length(chisq_residual_all) + 1]] <- res1$sig_cells
      }
    }
    # 方法二 KW
    res2 <- run_kw_analysis(df_ind, d, layer_name)
    if (!is.null(res2)) {
      kw_summary_all[[length(kw_summary_all) + 1]] <- res2$summary
      if (!is.null(res2$pairwise)) {
        kw_pairwise_all[[length(kw_pairwise_all) + 1]] <- res2$pairwise
      }
    }
    # 方法三 BF
    res3 <- run_bf_analysis(df_ind, d, layer_name)
    if (!is.null(res3)) {
      bf_summary_all[[length(bf_summary_all) + 1]]    <- res3$summary
      bf_dispersion_all[[length(bf_dispersion_all) + 1]] <- res3$dispersion
    }
    # 方法四 分层多项logistic
    res4 <- run_multinom_layer(df_ind, d, layer_name)
    if (!is.null(res4)) {
      multinom_layer_all[[length(multinom_layer_all) + 1]] <- res4
    }
  }
}

# ----------8. 运行交互模型（全样本） ----------
interact_res_all <- list()
for(d in dims){
  cat("\n===== 交互模型 维度：",d,"=====\n")
  res_inter <- run_multinom_interaction(individual_all, d)
  if(!is.null(res_inter)){
    interact_res_all[[length(interact_res_all)+1]] <- res_inter
  }
}
library(purrr)
# ----------9. 组装输出数据集 ----------
df_chisq_sum <- bind_rows(chisq_summary_all) %>% rename(`χ²值` = chisq_val)
df_chisq_resi <- bind_rows(chisq_residual_all)
df_kw_sum <- bind_rows(kw_summary_all)
df_kw_pair <- bind_rows(kw_pairwise_all)
df_bf_sum <- bind_rows(bf_summary_all)
df_bf_disp <- bind_rows(bf_dispersion_all)
df_multi_layer <- bind_rows(multinom_layer_all)

df_interact_test <- map_dfr(interact_res_all, "interaction_test")
df_interact_coef <- map_dfr(interact_res_all, "interaction_coef")

# ----------10. 导出Excel ----------
library(writexl)
write_xlsx(
  list(
    "1_卡方检验汇总" = df_chisq_sum,
    "2_调整标准化残差明细" = df_chisq_resi,
    "3_KW检验汇总" = df_kw_sum,
    "4_Dunn两两比较" = df_kw_pair,
    "5_BF检验汇总" = df_bf_sum,
    "6_各组离散度描述" = df_bf_disp,
    "7_多项Logistic分层" = df_multi_layer,
    "8_交互项似然比检验" = df_interact_test,
    "9_交互项系数RRR" = df_interact_coef
  ),
  path = out_file
)
cat("\n✅全部分析完成，输出文件：", out_file,"\n")
#=========================part2===============================
library(ggplot2)
library(dplyr)
library(stringr)
library(fmsb)

# ========== 数据集 ==========
radar_raw <- df_all_long %>%
  pivot_longer(
    cols = c(医师, 技师, 合计),
    names_to = "人员分组",
    values_to = "人数"
  ) %>%
  rename(维度 = 统计维度, 类别 = 类别名称) %>%
  group_by(维度, 医院, 人员分组) %>%
  mutate(
    总人数 = sum(人数),
    占比 = 人数 / 总人数 * 100
  ) %>%
  ungroup() %>%
  mutate(
    医院简 = case_when(
      str_detect(医院,"定西市中医院") ~ "定西",
      str_detect(医院,"酒泉") ~ "酒泉",
      str_detect(医院,"中附院") ~ "中附院",
      str_detect(医院,"中肿甘肃医院") ~ "中肿"
    ),
    医院简 = factor(医院简, levels = c("定西","酒泉","中附院","中肿")),
    人员分组 = factor(人员分组, levels = c("医师","技师","合计"))
  )
#str(radar_raw)
radar_physician <- radar_raw %>% filter(人员分组 == "医师")
radar_technician <- radar_raw %>% filter(人员分组 == "技师")
radar_total <- radar_raw %>% filter(人员分组 == "合计")

lev_age    <- c("≤35岁", "35-45岁", "45-55岁", "＞55岁")
lev_title  <- c("正高", "副高", "中级", "初级")
lev_edu    <- c("博士", "硕士", "本科", "大专", "中专")
lev_post   <- c("医师", "技师")

radar_raw <- radar_raw %>%
  mutate(
    类别 = case_when(
      维度 == "年龄段"     ~ factor(类别, levels = lev_age),
      维度 == "职称"       ~ factor(类别, levels = lev_title),
      维度 == "学历"       ~ factor(类别, levels = lev_edu),
      维度 == "岗位类别"   ~ factor(类别, levels = lev_post)
    )
  )

sig_map <- tibble(维度 = character(0), sig_text = character(0))
plot_radar_fmsb <- function(dim_name, sig_df, sub_data = radar_physician){
  
  d_sub <- sub_data %>%
    filter(维度 == dim_name) %>%
    filter(!is.na(类别))
  
  sig_txt <- sig_df %>% filter(维度 == dim_name) %>% pull(sig_text)
  if(length(sig_txt)==0) sig_txt <- ""
  
  dup_check <- d_sub %>% count(医院简,类别) %>% filter(n>1)
  if(nrow(dup_check)>0){
    cat("维度【",dim_name,"】发现重复行:\n")
    print(dup_check)
  }
  
  d_agg <- d_sub %>%
    group_by(医院简, 类别) %>%
    summarise(占比 = mean(占比, na.rm = TRUE), .groups = "drop")
  
  d_wide <- d_agg %>%
    pivot_wider(names_from = 类别, values_from = 占比) %>%
    tibble::column_to_rownames("医院简")
  
  max_y <- max(d_agg$占比, na.rm = TRUE)
  y_upper <- ceiling(max_y / 20) * 20
  seg_num <- y_upper / 20
  
  max_row <- rep(y_upper, ncol(d_wide))
  min_row <- rep(0, ncol(d_wide))
  data_radar <- rbind(max_row, min_row, d_wide)
  
  col_pal <- c("#2E86AB","#A23B72","#F18F01","#C73E1D")
  axis_labels <- seq(0, y_upper, by = 20)
  
  radarchart(
    data_radar,
    axistype = 1,
    pcol = col_pal,
    pfcol = NA,
    plwd = 2.2,
    plty = 1,
    cglcol = "grey70",
    cglty = 1,
    cglwd = 1,
    axislabcol = "black",   # ✅关闭原生自带的小数轴标签！！
    caxislabels = axis_labels,
    vlcex = 0.8,
    calcex = 0.7,
    seg = seg_num,
    title = paste0(dim_name,"人才结构",ifelse(sig_txt=="","",paste0("\n两两比较：",sig_txt)))
  )
  
  # ========== 手动叠加绘制整数刻度标签，覆盖原生小数 ==========
  r_vals <- seq(0, 1, length.out = seg_num + 1)
  text(x = r_vals, y = rep(0,length(r_vals)), labels = axis_labels, cex = 0.7, col = "black")
  
  legend("topright", legend = rownames(d_wide), col = col_pal, lty = 1, lwd =2.2, bty = "n")
}


# RStudio预览
dev.off()
cairo_pdf("雷达图_医师_技师_合计.pdf", width = 18, height = 14,
          family = "SimSun")  
par(mfrow = c(3,3), mar = c(2.5,2.5,3.5,2.5))
# 第3行：合计
plot_radar_fmsb("年龄段", sig_map, sub_data = radar_total)
plot_radar_fmsb("职称", sig_map, sub_data = radar_total)
plot_radar_fmsb("学历", sig_map, sub_data = radar_total)
# 第1行：医师
plot_radar_fmsb("年龄段", sig_map, sub_data = radar_physician)
plot_radar_fmsb("职称", sig_map, sub_data = radar_physician)
plot_radar_fmsb("学历", sig_map, sub_data = radar_physician)

# 第2行：技师
plot_radar_fmsb("年龄段", sig_map, sub_data = radar_technician)
plot_radar_fmsb("职称", sig_map, sub_data = radar_technician)
plot_radar_fmsb("学历", sig_map, sub_data = radar_technician)



dev.off()

################################英文版图片##################################
radar_raw <- df_all_long %>%
  pivot_longer(
    cols = c(医师, 技师, 合计),
    names_to = "人员分组",
    values_to = "人数"
  ) %>%
  rename(维度 = 统计维度, 类别 = 类别名称) %>%
  group_by(维度, 医院, 人员分组) %>%
  mutate(
    总人数 = sum(人数),
    占比 = 人数 / 总人数 * 100
  ) %>%
  ungroup() %>%
  mutate(
    医院简 = case_when(
      str_detect(医院,"定西市中医院") ~ "定西",
      str_detect(医院,"酒泉") ~ "酒泉",
      str_detect(医院,"中附院") ~ "中附院",
      str_detect(医院,"中肿甘肃医院") ~ "中肿"
    ),
    医院简 = factor(医院简, levels = c("定西","酒泉","中附院","中肿")),
    人员分组 = factor(人员分组, levels = c("医师","技师","合计"))
  )

radar_raw <- radar_raw %>%
  rename(
    Dimension = 维度,
    Category = 类别,
    Hospital = 医院,
    Staff_Group = 人员分组,
    Count = 人数,
    Total_Count = 总人数,
    Proportion = 占比,
    Hospital_Short = 医院简
  ) %>%
  mutate(
    Staff_Group = factor(Staff_Group,
                         levels = c("医师","技师","合计"),
                         labels = c("Physician","Technician","Total")),
    Dimension = factor(Dimension,
                       levels = c("年龄段","职称","学历","岗位类别"),
                       labels = c("Age","Technical title","Education","Post category")),
    Category = case_when(
      Dimension == "Age" ~ factor(Category,
                                  levels = c("≤35岁", "35-45岁", "45-55岁", "＞55岁"),
                                  labels = c("≤35 years","35‑45 years","45‑55 years",">55 years")),
      Dimension == "Technical title" ~ factor(Category,
                                              levels = c("正高", "副高", "中级", "初级"),
                                              labels = c("Chief physician"," Associate chief physician","Middle","Junior")),
      Dimension == "Education" ~ factor(Category,
                                        levels = c("博士", "硕士", "本科", "大专", "中专"),
                                        labels = c("PhD","Master","Bachelor","College","Secondary")),
      Dimension == "Post category" ~ factor(Category,
                                            levels = c("医师", "技师"),
                                            labels = c("Physician","Technician"))
    ),
    # 【修正：使用真实Hospital完整字符串匹配缩写】
    Hospital_Short = case_when(
      Hospital == "定西市中医院" ~ "DXZY",
      Hospital == "上海市第一人民医院酒泉医院（酒泉市人民医院）" ~ "SHJQ",
      Hospital == "中附院" ~ "LHGS",
      Hospital == "中肿甘肃医院" ~ "ZZGS",
      TRUE ~ as.character(Hospital_Short)
    ) %>% factor()
  )
# 2. 拆分数据集
radar_physician <- radar_raw %>% filter(Staff_Group == "Physician")
radar_technician <- radar_raw %>% filter(Staff_Group == "Technician")
radar_total      <- radar_raw %>% filter(Staff_Group == "Total")
# 3. 显著性表（字段同步英文）
sig_map <- tibble(Dimension = character(0), sig_text = character(0))
# 4. 雷达绘图函数（全英文、标尺6pt、线条加粗、字体放大）
plot_radar_fmsb <- function(dim_name, sig_df, sub_data = radar_physician){
  
  d_sub <- sub_data %>%
    filter(Dimension == dim_name) %>%
    filter(!is.na(Category))
  
  # 空数据防御
  if(nrow(d_sub) == 0){
    warning(sprintf("[%s] No valid data, skip plot", dim_name))
    plot.new()
    text(0.5,0.5, labels = sprintf("%s\nNo data", dim_name), cex = 1.2)
    return(invisible(NULL))
  }
  
  sig_txt <- sig_df %>% filter(Dimension == dim_name) %>% pull(sig_text)
  if(length(sig_txt)==0) sig_txt <- ""
  
  dup_check <- d_sub %>% count(Hospital_Short, Category) %>% filter(n>1)
  if(nrow(dup_check)>0){
    cat("Dimension [",dim_name,"] duplicated rows detected:\n")
    print(dup_check)
  }
  
  d_agg <- d_sub %>%
    group_by(Hospital_Short, Category) %>%
    summarise(Proportion = mean(Proportion, na.rm = TRUE), .groups = "drop")
  
  if(nrow(d_agg)==0 || all(is.na(d_agg$Proportion))){
    warning(sprintf("[%s] All proportion NA, skip plot", dim_name))
    plot.new()
    text(0.5,0.5, labels = sprintf("%s\nNo valid proportion", dim_name), cex =1.2)
    return(invisible(NULL))
  }
  
  d_wide <- d_agg %>%
    pivot_wider(names_from = Category, values_from = Proportion) %>%
    tibble::column_to_rownames("Hospital_Short")
  
  max_y <- max(d_agg$Proportion, na.rm = TRUE)
  y_upper <- ceiling(max_y / 20) * 20
  seg_num <- y_upper / 20
  
  max_row <- rep(y_upper, ncol(d_wide))
  min_row <- rep(0, ncol(d_wide))
  data_radar <- rbind(max_row, min_row, d_wide)
  
  col_pal <- c("#2E86AB","#A23B72","#F18F01","#C73E1D")
  axis_labels <- seq(0, y_upper, by = 20)
  
  radarchart(
    data_radar,
    axistype = 1,
    pcol = col_pal,
    pfcol = NA,
    plwd = 3.0,
    plty = 1,
    cglcol = "grey70",
    cglty = 1,
    cglwd = 1.2,
    axislabcol = "black",
    caxislabels = axis_labels,
    vlcex = 0.95,
    calcex = 0.75,
    seg = seg_num,
    title = paste0(dim_name," structure",
                   ifelse(sig_txt=="","",paste0("\nPair‑wise comparison: ",sig_txt)))
  )
  
  # 标尺数字保持6pt，cex基准1=12pt → cex=6/12
  r_vals <- seq(0, 1, length.out = seg_num + 1)
  text(x = r_vals, y = rep(0,length(r_vals)), labels = axis_labels, cex = 6/12, col = "black")
  
  legend("topright", legend = rownames(d_wide), col = col_pal, lty = 1, lwd =3.0, bty = "n", cex = 0.85)
}
# 5. 输出PDF：Times New Roman容错，3行3列
while(dev.cur()>1) dev.off()
font_family <- if ("Times New Roman" %in% names(pdfFonts())) "Times New Roman" else "Arial"
cairo_pdf("Radar_Physician_Technician_Total.pdf", width = 18, height = 14,
          family = font_family)  
par(mfrow = c(3,3), mar = c(2.8,2.8,3.8,2.8))
# Row3: Total
plot_radar_fmsb("Age", sig_map, sub_data = radar_total)
plot_radar_fmsb("Technical title", sig_map, sub_data = radar_total)
plot_radar_fmsb("Education", sig_map, sub_data = radar_total)
# Row1: Physician
plot_radar_fmsb("Age", sig_map, sub_data = radar_physician)
plot_radar_fmsb("Technical title", sig_map, sub_data = radar_physician)
plot_radar_fmsb("Education", sig_map, sub_data = radar_physician)
# Row2: Technician
plot_radar_fmsb("Age", sig_map, sub_data = radar_technician)
plot_radar_fmsb("Technical title", sig_map, sub_data = radar_technician)
plot_radar_fmsb("Education", sig_map, sub_data = radar_technician)
dev.off()
#==============================part3===================================
library(dplyr)
library(ggplot2)
library(patchwork)
library(scales)
library(tidyverse)

# final_single_table ：你的宽表，12行；行顺序：1‑4年龄，5‑8学历，9‑12职称
# 行索引对应：
# 1‑4：年龄维度；5‑8：学历维度；9‑12：职称维度

final_single_table %>%
  # 增加维度标记
  mutate(
    dim_index = row_number(),
    维度 = case_when(
      dim_index %in% 1:4 ~ "年龄",
      dim_index %in% 5:8 ~ "学历",
      dim_index %in% 9:12 ~ "职称"
    )
  ) %>%
  select(-dim_index) %>%
  # pivot_longer：把所有"_医师""_技师"列拉长
  pivot_longer(
    cols = -c(类别, 维度),
    names_to = c("组别","人员类型"),
    names_sep = "_",
    values_to = "人数"
  ) -> plot_data

# ------------------- 校验 -------------------
plot_data %>% count(组别,人员类型,维度)
head(plot_data,15)

# 可选：把人数转为整数（防止浮点）
plot_data <- plot_data %>% mutate(人数 = as.integer(round(人数,0)))

# 【重要】你当前final_single_table缺少三家医院的列：
# 中附院_医师,中附院_技师
# 中肿甘肃医院_医师,中肿甘肃医院_技师
# 上海市第一人民医院酒泉医院（酒泉市人民医院）_医师,上海市第一人民医院酒泉医院（酒泉市人民医院）_技师
# 把这6列加到final_single_table，pivot_longer会自动识别，不需要改代码。

# 输出csv备份，方便核对
# 修复编码，把全角/长破折号替换为普通短横
write.csv(plot_data, "plot_data_backup.csv", row.names = FALSE, fileEncoding = "UTF-8")


# ===================== 全局组别固定顺序（X轴） =====================
all_group_levels <- c("定西市中医院",
                      "上海市第一人民医院酒泉医院（酒泉市人民医院）",
                      "中附院",
                      "中肿甘肃医院",
                      "甘肃",
                      "全国",
                      "广东")

# 全部7组筛选 + factor固定顺序
current_data <- plot_data %>%
  filter(组别 %in% all_group_levels) %>%
  mutate(组别 = factor(组别, levels = all_group_levels))

cat("✅ 数据筛选完成，X轴组别：", paste(levels(current_data$组别),collapse = "; "),"\n")

# --------------------------
# 1）医师数据集：计算组‑维度内百分比
# --------------------------
chart_data_phy <- current_data %>%
  filter(人员类型 == "医师") %>%
  group_by(组别, 维度) %>%
  mutate(百分比 = 人数 / sum(人数, na.rm = TRUE)) %>%
  ungroup()

# --------------------------
# 2）技师数据集
# --------------------------
chart_data_tec <- current_data %>%
  filter(人员类型 == "技师") %>%
  group_by(组别, 维度) %>%
  mutate(百分比 = 人数 / sum(人数, na.rm = TRUE)) %>%
  ungroup()

# --------------------------
# 3）医师+技师合并数据集
# --------------------------
chart_data_total <- current_data %>%
  group_by(组别, 维度, 类别) %>%
  summarise(人数 = sum(人数, na.rm = TRUE), .groups = "drop") %>%
  group_by(组别, 维度) %>%
  mutate(百分比 = 人数 / sum(人数, na.rm = TRUE)) %>%
  ungroup()

# ===================== SCI配色 & 主题（原样保留） =====================
sci_colors <- c(
  "<35岁" = "#4A90D9", "35-44岁" = "#7B68EE", "45-54岁" = "#F5A623", ">55岁" = "#D0021B",
  "研究生" = "#4A90D9", "本科" = "#7B68EE", "大专" = "#F5A623", "中专" = "#D0021B",
  "正高" = "#4A90D9", "副高" = "#7B68EE", "中级" = "#F5A623", "初级" = "#D0021B"
)

theme_sci <- theme_minimal(base_size = 14, base_family = "Arial") +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5, margin = margin(b = 15)),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11, color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.title.y = element_text(size = 14, face = "bold", margin = margin(r = 10)),
    axis.ticks.x = element_blank(),
    axis.line.x = element_line(color = "black", linewidth = 0.5),
    axis.line.y = element_line(color = "black", linewidth = 0.5),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 11),
    legend.key.size = unit(0.5, "cm"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    plot.margin = margin(20, 20, 20, 20)
  )

dim_titles <- c("年龄" = "Age Distribution",
                "学历" = "Education Level",
                "职称" = "Professional Title")

# ===================== 封装绘图函数：输入数据集+总标题，返回拼接图 =====================
make_three_panel_plot <- function(plot_df, main_title){
  plist <- list()
  for(dim in c("年龄","学历","职称")){
    d <- plot_df %>% filter(维度 == dim)
    p <- ggplot(d, aes(x = 组别, y = 百分比, fill = 类别)) +
      geom_bar(stat = "identity", position = "fill", width = 0.65, color = "white", linewidth = 0.3) +
      scale_fill_manual(values = sci_colors) +
      scale_y_continuous(labels = percent_format(accuracy = 1), expand = c(0,0), limits = c(0,1)) +
      labs(title = dim_titles[dim], x = NULL, y = "Proportion (%)", fill = "Category") +
      theme_sci
    plist[[dim]] <- p
  }
  combine_p <- plist[["年龄"]] + plist[["学历"]] + plist[["职称"]] +
    plot_layout(ncol = 3, guides = "collect") &
    plot_annotation(title = main_title,
                    theme = theme(plot.title = element_text(face="bold", size=18, hjust=0.5)))
  return(combine_p)
}

# ===================== 分别生成三张图并导出 =====================
library(dplyr)
library(ggplot2)
library(patchwork)
library(scales)

# ===================== 全局组别固定顺序（X轴） =====================
all_group_levels <- c("定西市中医院",
                      "上海市第一人民医院酒泉医院（酒泉市人民医院）",
                      "中附院",
                      "中肿甘肃医院",
                      "甘肃",
                      "全国",
                      "广东")

# 全部7组筛选 + factor固定顺序
current_data <- plot_data %>%
  filter(组别 %in% all_group_levels) %>%
  mutate(组别 = factor(组别, levels = all_group_levels))

cat("✅ 数据筛选完成，X轴组别：", paste(levels(current_data$组别),collapse = "; "),"\n")

# --------------------------
# 1）医师数据集：计算组‑维度内百分比
# --------------------------
chart_data_phy <- current_data %>%
  filter(人员类型 == "医师") %>%
  group_by(组别, 维度) %>%
  mutate(百分比 = 人数 / sum(人数, na.rm = TRUE)) %>%
  ungroup()

# --------------------------
# 2）技师数据集
# --------------------------
chart_data_tec <- current_data %>%
  filter(人员类型 == "技师") %>%
  group_by(组别, 维度) %>%
  mutate(百分比 = 人数 / sum(人数, na.rm = TRUE)) %>%
  ungroup()

# --------------------------
# 3）医师+技师合并数据集
# --------------------------
chart_data_total <- current_data %>%
  group_by(组别, 维度, 类别) %>%
  summarise(人数 = sum(人数, na.rm = TRUE), .groups = "drop") %>%
  group_by(组别, 维度) %>%
  mutate(百分比 = 人数 / sum(人数, na.rm = TRUE)) %>%
  ungroup()

# ===================== SCI配色 & 主题（原样保留） =====================
sci_colors <- c(
  "<35岁" = "#4A90D9", "35-44岁" = "#7B68EE", "45-54岁" = "#F5A623", ">55岁" = "#D0021B",
  "研究生" = "#4A90D9", "本科" = "#7B68EE", "大专" = "#F5A623", "中专" = "#D0021B",
  "正高" = "#4A90D9", "副高" = "#7B68EE", "中级" = "#F5A623", "初级" = "#D0021B"
)

theme_sci <- theme_minimal(base_size = 14, base_family = "SimSun") +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5, margin = margin(b = 15)),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11, color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.title.y = element_text(size = 14, face = "bold", margin = margin(r = 10)),
    axis.ticks.x = element_blank(),
    axis.line.x = element_line(color = "black", linewidth = 0.5),
    axis.line.y = element_line(color = "black", linewidth = 0.5),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 11),
    legend.key.size = unit(0.5, "cm"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    plot.margin = margin(20, 20, 20, 20)
  )

dim_titles <- c("年龄" = "Age Distribution",
                "学历" = "Education Level",
                "职称" = "Professional Title")

# ===================== 封装绘图函数：输入数据集+总标题，返回拼接图 =====================
make_three_panel_plot <- function(plot_df, main_title){
  plist <- list()
  
  # 每个维度固定业务顺序（不要按占比乱排序）
  level_list <- list(
    "年龄" = c("<35岁","35-44岁","45-54岁",">55岁"),
    "学历" = c("研究生","本科","大专","中专"),
    "职称" = c("正高","副高","中级","初级")
  )
  
  for(dim in c("年龄","学历","职称")){
    d <- plot_df %>% 
      filter(维度 == dim) %>%
      mutate(类别 = factor(类别, levels = level_list[[dim]]))
    
    p <- ggplot(d, aes(x = 组别, y = 百分比, fill = 类别)) +
      geom_bar(stat = "identity", position = "fill", width = 0.65, color = "white", linewidth = 0.3) +
      geom_text(
        aes(label = ifelse(百分比 >= 0.02, scales::percent(百分比,accuracy = 1), "")),
        position = position_fill(vjust = 0.5),
        size = 3.2,
        color = "black"
      ) +
      scale_fill_manual(values = sci_colors, drop = FALSE) +
      scale_y_continuous(labels = percent_format(accuracy = 1), expand = c(0,0), limits = c(0,1)) +
      labs(title = dim_titles[dim], x = NULL, y = "Proportion (%)", fill = "Category") +
      theme_sci
    plist[[dim]] <- p
  }
  
  combine_p <- plist[["年龄"]] + plist[["学历"]] + plist[["职称"]] +
    plot_layout(ncol = 3) &   # 删掉 guides="collect"，不再合并图例
    plot_annotation(title = main_title,
                    theme = theme(plot.title = element_text(face="bold", size=18, hjust=0.5)))
  return(combine_p)
}


# ===================== 分别生成三张图并导出 =====================
# ===================== 分别生成三张图并导出 =====================
p_physician <- make_three_panel_plot(chart_data_phy, main_title = "Physician: 4 Hospitals vs Reference Groups")
p_technician <- make_three_panel_plot(chart_data_tec, main_title = "Technician: 4 Hospitals vs Reference Groups")
p_all <- make_three_panel_plot(chart_data_total, main_title = "Physician + Technician Combined: 4 Hospitals vs Reference Groups")

# print(p_physician)
# print(p_technician)
# print(p_all)

# 医师
ggsave(filename = "SCI_4Hosp_vs_Baseline_医师.tiff", plot = p_physician, width = 22, height = 8, dpi = 300, compression = "lzw")
ggsave(filename = "SCI_4Hosp_vs_Baseline_医师.pdf", plot = p_physician, width = 22, height = 8, dpi = 300)

# 技师
ggsave(filename = "SCI_4Hosp_vs_Baseline_技师.tiff", plot = p_technician, width = 22, height = 8, dpi = 300, compression = "lzw")
ggsave(filename = "SCI_4Hosp_vs_Baseline_技师.pdf", plot = p_technician, width = 22, height = 8, dpi = 300)

# 总合并
ggsave(filename = "SCI_4Hosp_vs_Baseline_总合并.tiff", plot = p_all, width = 22, height = 8, dpi = 300, compression = "lzw")
ggsave(filename = "SCI_4Hosp_vs_Baseline_总合并.pdf", plot = p_all, width = 22, height = 8, dpi = 300)

cat("✅ 全部3套图绘制完成，已输出 tiff + pdf 双格式\n")

library(Cairo)

safe_save <- function(p, file_tiff, file_pdf, w=28, h=10){
  # tiff 保持原有逻辑不变
  ggsave(file_tiff, plot = p, width = w, height = h, dpi = 300, compression = "lzw")
  
  # pdf：不用ggsave+wrap_elements，直接底层设备打开+print(p)，解决patchwork裁切+兼容showtext中文
  cairo_pdf(file_pdf, width = w, height = h,family = "SimSun")
  print(p)
  dev.off()
}

# 生成图片对象
p_physician <- make_three_panel_plot(chart_data_phy, main_title = "Physician: 4 Hospitals vs Reference Groups")
p_technician <- make_three_panel_plot(chart_data_tec, main_title = "Technician: 4 Hospitals vs Reference Groups")
p_all <- make_three_panel_plot(chart_data_total, main_title = "Physician + Technician Combined: 4 Hospitals vs Reference Groups")

# 保存
safe_save(p_physician,"SCI_4Hosp_vs_Baseline_医师.tiff","SCI_4Hosp_vs_Baseline_医师.pdf")
safe_save(p_technician,"SCI_4Hosp_vs_Baseline_技师.tiff","SCI_4Hosp_vs_Baseline_技师.pdf")
safe_save(p_all,"SCI_4Hosp_vs_Baseline_总合并.tiff","SCI_4Hosp_vs_Baseline_总合并.pdf")

cat("✅导出完成\n")
#===============================part 3==========================



#############table S5#####################
library(tidyverse)
library(fixest)
library(ggbreak)
library(openxlsx)
library(kableExtra)

# ====================== 1.原始数据 ======================
df_raw <- tribble(
  ~city,~year,~卫技,~执业助理医师,~执业医师,~注册护士,
  "甘肃",2016,5.18,2.04,1.65,1.94,
  "甘肃",2017,5.62,2.15,1.74,2.23,
  "甘肃",2018,5.93,2.25,1.82,2.42,
  "甘肃",2019,6.76,2.38,1.90,3.00,
  "甘肃",2020,7.55,2.65,2.15,3.41,
  "甘肃",2021,8.08,2.84,2.33,3.68,
  "甘肃",2022,8.32,2.90,2.40,3.80,
  "甘肃",2023,8.95,3.16,2.65,4.07,
  "甘肃",2024,9.86,3.67,3.01,4.41,
  "甘肃",2025,NA,3.89,3.23,4.57,
  
  "兰州",2017,9.45,3.67,3.35,4.30,
  "兰州",2018,9.80,3.72,3.40,4.56,
  "兰州",2019,10.48,3.78,3.48,5.09,
  "兰州",2020,9.52,3.41,3.15,4.70,
  "兰州",2021,10.23,3.66,3.37,5.12,
  "兰州",2022,11.02,3.85,3.54,5.46,
  "兰州",2023,11.70,4.15,3.87,5.77,
  "兰州",2024,11.77,4.38,4.03,5.68,
  "兰州",2025,NA,4.93,4.52,6.43,
  
  "酒泉",2017,7.28,2.72,2.24,3.05,
  "酒泉",2018,7.64,2.76,2.24,3.35,
  "酒泉",2019,8.34,2.91,2.33,3.74,
  "酒泉",2020,8.92,3.03,2.41,4.13,
  "酒泉",2021,9.20,3.12,2.54,4.28,
  "酒泉",2022,9.55,3.28,2.74,4.34,
  "酒泉",2023,10.07,3.42,2.87,4.58,
  "酒泉",2024,10.73,3.94,3.25,4.74,
  "酒泉",2025,NA,4.12,3.40,4.79,
  
  "定西",2017,4.11,1.70,1.23,1.48,
  "定西",2018,4.34,1.82,1.35,1.61,
  "定西",2019,5.10,2.00,1.47,2.06,
  "定西",2020,6.04,2.36,1.78,2.51,
  "定西",2021,6.68,2.51,1.92,2.83,
  "定西",2022,7.10,2.68,2.10,3.04,
  "定西",2023,7.94,2.98,2.42,3.41,
  "定西",2024,8.80,3.47,2.74,3.71,
  "定西",2025,NA,3.91,3.17,4.07,
  
  "天水",2017,4.22,1.51,1.19,1.67,
  "天水",2018,4.60,1.63,1.27,1.87,
  "天水",2019,5.48,1.78,1.39,2.51,
  "天水",2020,6.80,2.21,1.73,3.14,
  "天水",2021,6.95,2.30,1.83,3.23,
  "天水",2022,7.06,2.34,1.88,3.26,
  "天水",2023,7.42,2.54,2.10,3.38,
  "天水",2024,8.48,3.15,2.49,3.75,
  "天水",2025,NA,3.31,2.66,3.84,
  
  "武威",2017,5.81,2.03,1.72,2.65,
  "武威",2018,6.63,2.32,1.93,3.06,
  "武威",2019,7.31,2.47,1.92,3.46,
  "武威",2020,9.50,3.37,2.71,4.47,
  "武威",2021,9.91,3.48,2.83,4.74,
  "武威",2022,10.09,3.52,2.87,4.83,
  "武威",2023,10.52,3.69,3.05,4.85,
  "武威",2024,11.24,4.10,3.35,5.04,
  "武威",2025,NA,4.36,3.68,5.26,
  
  "陇南",2017,4.12,1.31,1.52,1.25,
  "陇南",2018,4.17,1.33,0.92,1.34,
  "陇南",2019,4.83,1.64,1.10,1.80,
  "陇南",2020,5.67,1.84,1.26,2.26,
  "陇南",2021,5.96,2.02,1.42,2.49,
  "陇南",2022,5.94,2.07,1.48,2.55,
  "陇南",2023,6.95,2.52,1.83,2.98,
  "陇南",2024,7.76,2.97,2.01,3.28,
  "陇南",2025,NA,3.21,2.23,3.42,
  
  "平凉",2017,5.51,2.17,1.60,2.00,
  "平凉",2018,5.71,2.36,1.73,2.12,
  "平凉",2019,6.53,2.56,1.89,2.67,
  "平凉",2020,7.75,3.03,2.33,3.26,
  "平凉",2021,8.69,3.32,2.61,3.70,
  "平凉",2022,9.35,3.46,2.81,4.08,
  "平凉",2023,10.12,3.87,3.09,4.43,
  "平凉",2024,10.88,4.27,3.49,4.70,
  "平凉",2025,NA,4.51,3.73,4.73,
  
  "白银",2017,5.34,1.93,1.54,2.25,
  "白银",2018,5.43,2.08,1.67,2.22,
  "白银",2019,6.44,2.19,1.75,2.91,
  "白银",2020,7.67,2.63,2.09,3.44,
  "白银",2021,8.02,2.81,2.32,3.56,
  "白银",2022,8.10,2.85,2.39,3.67,
  "白银",2023,8.30,3.02,2.60,4.75,
  "白银",2024,8.79,3.42,2.83,4.79,
  "白银",2025,NA,3.70,3.06,5.03
)

# ====================== 2.数据集构建 ======================
treat_timing <- tribble(
  ~city,~interv_year,
  "兰州",2022,
  "定西",2023,
  "酒泉",2023
)

# 地市面板（不含甘肃）
df_panel <- df_raw %>%
  filter(city != "甘肃") %>%
  left_join(treat_timing, by = "city") %>%
  mutate(interv_year = replace_na(interv_year, 9999L)) %>%
  pivot_longer(cols = c(卫技,执业医师,注册护士), names_to = "staff", values_to = "value") %>%
  filter(!(staff=="卫技" & year==2025)) %>%
  filter(year >= 2017) %>%
  mutate(
    post = ifelse(year >= interv_year, 1L, 0L),
    treat_unit = ifelse(city %in% treat_timing$city, 1L, 0L),
    city = factor(city)
  ) %>%
  drop_na(value)

# 甘肃单独数据集
df_gansu <- df_raw %>% filter(city=="甘肃") %>%
  pivot_longer(cols = c(卫技,执业医师,注册护士), names_to="staff",values_to="value") %>%
  filter(!(staff=="卫技" & year==2025)) %>%
  drop_na(value)

# ====================== 3.地市绘图函数（原有逻辑不变） ======================
col_all <- c("兰州"="#E64B35","定西"="#4DBBD5","酒泉"="#3C5488",
             "天水"="#8491B4","武威"="#00A087","陇南"="#F39B7F",
             "平凉"="#7E6148","白银"="#91D1C2")
shape_all <- c("兰州"=16,"定西"=17,"酒泉"=18,
               "天水"=1,"武威"=1,"陇南"=1,"平凉"=1,"白银"=1)
linewidth_map <- c("兰州"=2.0,"定西"=2.0,"酒泉"=2.0,
                   "天水"=0.6,"武威"=0.6,"陇南"=0.6,"平凉"=0.6,"白银"=0.6)
legend_order <- c("兰州","定西","酒泉","天水","武威","陇南","平凉","白银")

plot_sci_figure <- function(dat_sub, outname_base, y_break=NULL, y_scales=0.4, label_nudge_y = 0.3){
  dat_plot <- dat_sub
  dat_label <- dat_plot %>% filter(city %in% c("兰州","定西","酒泉"))
  
  p <- ggplot(dat_plot,aes(x=year,y=value,color=city,shape=city,group=city))+
    geom_line(aes(linewidth = city))+
    geom_point(size=ifelse(dat_plot$city %in% c("兰州","定西","酒泉"),2.3,1.4))+
    geom_text(data = dat_label,
              aes(label = round(value,2)),
              position = position_nudge(y = label_nudge_y),
              vjust = 0,
              size = 2.6,
              family = "Times New Roman",
              show.legend = FALSE)+
    #geom_vline(xintercept=c(2022,2023),color="#D62728",linetype="dashed",linewidth=0.7)+
    scale_color_manual(values = col_all, breaks = legend_order)+
    scale_shape_manual(values = shape_all, breaks = legend_order)+
    scale_linewidth_manual(values = linewidth_map, guide="none")+
    labs(x="Year",y="Per 10 000 population",color="City",shape="City")+
    theme_bw(base_family = "Arial")+
    theme(
      axis.title = element_text(size=10),
      axis.text  = element_text(size=9),
      legend.text=element_text(size=8),
      legend.title=element_text(size=9),
      legend.key.size = unit(0.7,"cm"),
      panel.grid = element_blank(),
      panel.grid.minor = element_blank(),
      plot.margin = margin(8,5,5,5),
      panel.border = element_blank(),
      axis.line.x = element_line(linewidth=0.8),
      axis.line.y = element_line(linewidth=0.8),
      axis.line.x.top  = element_blank(),
      axis.line.y.right= element_blank()
    )
  if(!is.null(y_break)){
    p <- p + scale_y_break(y_break, scales=y_scales)
  }
  w <- 8.5
  h <- 5.5
  ggsave(paste0(outname_base,".png"), plot=p, dpi=300, width=w, height=h, device="png")
  cairo_pdf(paste0(outname_base,".pdf"), width = w, height = h, family = "Arial")
  print(p)
  dev.off()
  return(p)
}

# 输出地市图（不含甘肃）
walk(c("卫技","执业医师","注册护士"),function(s){
  plot_sci_figure(filter(df_panel,staff==s), paste0("fig_city_",s), label_nudge_y = 0.1)
})

# ====================== 4.【新增】甘肃单独绘图函数：观测值+拟合值+反事实线 ======================
plot_gansu_its_single <- function(staff_name, outname){
  dt_mod <- df_gansu %>%
    filter(staff == staff_name) %>%
    arrange(year) %>%
    mutate(
      time = row_number(),
      post = ifelse(year >=2022,1,0),
      time_post = time * post
    )
  mod <- feols(value ~ time + post + time_post, data=dt_mod, vcov="hetero")
  
  dt_mod <- dt_mod %>%
    mutate(
      fit_obs = predict(mod),
      # 反事实：post强制=0，政策从未发生
      fit_counterfactual = coef(mod)["(Intercept)"] + coef(mod)["time"] * time
    )
  
  p_gansu <- ggplot(dt_mod, aes(x=year))+
    geom_line(aes(y=value), color="#000000", linewidth=1.2)+
    geom_point(aes(y=value), color="#000000", size=2.2)+
    #geom_line(aes(y=fit_obs), color="#E64B35", linewidth=1.0, linetype="solid")+
    #geom_line(aes(y=fit_counterfactual), color="#4DBBD5", linewidth=1.0, linetype="dashed")+
    #geom_vline(xintercept = 2022, color="#D62728", linetype="dashed", linewidth=0.7)+
    scale_x_continuous(
      breaks = unique(dt_mod$year),
      expand = c(0.02,0.02)
    )+
    labs(x="Year", y="Per 10 000 population",
         caption = "Black: Observed; Red solid: ITS fitted; Blue dash: Counterfactual (no‑policy trend)")+
    theme_bw(base_family = "Arial")+
    theme(
      axis.title = element_text(size=11),
      axis.text  = element_text(size=9.5),
      panel.grid = element_blank(),
      plot.caption = element_text(size=8),
      panel.border = element_blank(),
      axis.line.x = element_line(linewidth=0.8),
      axis.line.y = element_line(linewidth=0.8),
      axis.line.x.top=element_blank(),axis.line.y.right=element_blank()
    )
  w <- 7
  h <- 4.5
  ggsave(paste0(outname,".png"), plot=p_gansu, dpi=300, width=w, height=h, device="png")
  cairo_pdf(paste0(outname,".pdf"), width=w, height=h, family="Arial")
  print(p_gansu)
  dev.off()
  return(p_gansu)
}

# 批量输出甘肃三张独立图：fig_gansu_卫技.png/pdf …
walk(c("卫技","执业医师","注册护士"),function(s){
  plot_gansu_its_single(s, paste0("fig_gansu_",s))
})

# ====================== 6.甘肃单组ITS回归-每万人数据(table S5) ======================
policy_yr_gansu <- 2022
its_gansu_res <- tibble()
for(ty in type_list){
  dt_mod <- df_gansu %>%
    filter(staff == ty) %>%
    arrange(year) %>%
    mutate(
      time = year-policy_yr_gansu,
      post = ifelse(year >= policy_yr_gansu, 1, 0),
      time_post = time * post
    )
  mod <- feols(
    value ~ time + post + time_post,
    data = dt_mod,
    vcov = "hetero"
  )#NW(~city + year, lag=2)
  resid_vec <- residuals(mod)
  dw_stat <- sum(diff(resid_vec)^2) / sum(resid_vec^2)
  
  coef_tb <- coeftable(mod) %>% as_tibble(rownames = "term")
  ci_tb <- confint(mod, vcov = vcov(mod)) %>%
    as_tibble(rownames = "term") %>%
    rename(ci_low = `2.5 %`, ci_high = `97.5 %`)
  
  full_coef <- left_join(coef_tb, ci_tb, by = "term")
  temp <- full_coef %>% mutate(staff = ty, dw_statistic = dw_stat)
  its_gansu_res <- bind_rows(its_gansu_res, temp)
}

its_gansu_out <- its_gansu_res %>%
  filter(term %in% c("post","time_post")) %>%
  mutate(
    estimate = round(Estimate,2),
    se = round(`Std. Error`,2),
    ci_low = round(ci_low,2),
    ci_high = round(ci_high,2),
    dw_statistic = round(dw_statistic,3),
    sig = case_when(
      `Pr(>|t|)` < 0.001 ~ "***",
      `Pr(>|t|)` < 0.01  ~ "**",
      `Pr(>|t|)` < 0.05  ~ "*",
      TRUE ~ ""
    ),
    p_sig = paste0(round(`Pr(>|t|)`,4), sig),
    ci_text = paste0("[", ci_low, ", ", ci_high, "]"),
    term_label = case_when(
      term == "post" ~ "level_shift",
      term == "time_post" ~ "slope_change"
    )
  ) %>%
  select(staff, term_label, estimate, se, ci_text, p_sig, dw_statistic)

its_gansu_out
write.xlsx(its_gansu_out, file = "ITS_gansu_result.xlsx")

its_gansu_out %>%
  mutate(
    term_cn = case_when(
      term_label == "level_shift" ~ "水平变化",
      term_label == "slope_change" ~ "斜率变化"
    )
  ) %>%
  select(staff, term_cn, estimate, se, ci_text, p_sig, dw_statistic) %>%
  kbl(
    col.names = c("人员类型","效应类型","系数","稳健标准误","95%置信区间","P值","DW统计量"),
    align = "llrrllr",
    escape = TRUE
  ) %>%
  kable_styling(full_width = FALSE) %>%
  add_header_above(c("甘肃省单组ITS：2022年政策效应估计" = 7))
##################tabele S7#############################

# ====================== 5.CITS‑C回归（兰州、定西、酒泉-每万人数据(tabele S7) ======================

library(dplyr)
library(tidyr)
library(fixest)
library(broom)
library(openxlsx)

#=============================
# 1. 设置处理组和对照组
#=============================

target_cities <- c("兰州", "定西", "酒泉")

pure_ctrl_cities <- c("天水", "武威", "陇南", "平凉", "白银")

type_list <- c("卫技", "执业医师", "注册护士")

treat_timing <- tibble(
  city = c("兰州", "定西", "酒泉"),
  policy_yr = c(2022, 2023, 2023)
)

#=============================
# 2. 循环拟合扩展CITS模型
#=============================

its_het_res <- tibble()

for (tc in target_cities) {
  
  for (ty in type_list) {
    
    policy_yr <- treat_timing$policy_yr[
      treat_timing$city == tc
    ]
    
    dt_mod <- df_panel %>%
      filter(
        staff == ty,
        city %in% c(tc, pure_ctrl_cities)
      ) %>%
      mutate(
        # 按处理地区对应干预年份中心化
        time = year - policy_yr,
        
        # 干预后变量
        post = ifelse(year >= policy_yr, 1, 0),
        
        # 处理组标识
        treat = ifelse(city == tc, 1, 0),
        
        # 干预前趋势差异项
        treat_time = treat * time,
        
        # 干预时点水平变化项
        treat_post = treat * post,
        
        # 干预后斜率变化项
        treat_time_post = treat * time * post
      )
    
    #=============================
    # 3. 扩展CITS模型
    #=============================
    
    mod <- feols(
      value ~ time + post + time:post +
        treat_time + treat_post + treat_time_post | city,
      data = dt_mod,
      vcov = "hetero"
    )
    
    # 提取回归系数
    coef_tb <- coeftable(mod) %>%
      as_tibble(rownames = "term")
    
    # 提取95%置信区间
    ci_tb <- confint(mod, vcov = vcov(mod)) %>%
      as_tibble(rownames = "term") %>%
      rename(
        ci_low = `2.5 %`,
        ci_high = `97.5 %`
      )
    
    full_coef <- left_join(
      coef_tb,
      ci_tb,
      by = "term"
    )
    
    temp <- full_coef %>%
      mutate(
        treat_city = tc,
        staff = ty,
        policy_year = policy_yr
      )
    
    its_het_res <- bind_rows(
      its_het_res,
      temp
    )
  }
}

#=============================
# 4. 整理趋势检验和CITS结果
#=============================


# 提取趋势平行检验及CITS估计结果
its_het_out <- its_het_res %>%
  filter(
    term %in% c(
      "treat_time",
      "treat_post",
      "treat_time_post"
    )
  ) %>%
  mutate(
    estimate = round(Estimate, 3),
    se = round(`Std. Error`, 3),
    ci_low = round(ci_low, 3),
    ci_high = round(ci_high, 3),
    
    p_value = `Pr(>|t|)`,
    
    p_sig = case_when(
      p_value < 0.0001 ~ "<0.0001",
      TRUE ~ sprintf("%.4f", p_value)
    ),
    
    sig = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ ""
    ),
    
    p_sig = paste0(p_sig, sig),
    
    ci_text = paste0(
      "[", ci_low, ", ", ci_high, "]"
    ),
    
    term_label = case_when(
      term == "treat_time" ~ "趋势平行性检验",
      term == "treat_post" ~ "水平变化组间差异",
      term == "treat_time_post" ~ "斜率变化组间差异"
    ),
    
    trend_result = case_when(
      term != "treat_time" ~ NA_character_,
      p_value < 0.05 ~ "存在趋势差异",
      TRUE ~ "未发现显著趋势差异"
    )
  ) %>%
  select(
    treat_city,
    staff,
    term_label,
    estimate,
    se,
    ci_text,
    p_sig,
    trend_result
  )


#=============================
# 5. 导出结果
#=============================
its_het_out
write.xlsx(
  its_het_out,
  file = "ITS_extended_CITS_results.xlsx",
  rowNames = FALSE
)

#########################甘肃单组ITS回归-纯人数数据(table S6)################
library(tidyverse)
library(fixest)
library(ggbreak)

# ========== 1.甘肃原始绝对人数 ==========
gansu_abs <- tribble(
  ~year, ~卫技, ~执业医师, ~注册护士,
  2017, 72810, 25023, 33659,
  2018, 77060, 25881, 36124,
  2019, 85343, 26137, 42293,
  2020, 90287, 28070, 44856,
  2021, 103005,32024, 50212,
  2022, 106951,32612, 51908,
  2023, 113739,35551, 54971,
  2024, 124596,40399, 59107
) %>%
  pivot_longer(cols = c(卫技,执业医师,注册护士), names_to="staff", values_to="value")

type_list <- c("卫技","执业医师","注册护士")
policy_yr <- 2022

# ========== 2.逐指标ITS拟合，收集拟合值+反事实+系数 ==========
its_fit <- tibble()
its_res <- tibble()

for(ty in type_list){
  dt <- gansu_abs %>% filter(staff==ty) %>% arrange(year) %>%
    mutate(time = year- policy_yr,
           post = ifelse(year>=policy_yr,1L,0L),
           time_post = time*post)
  mod <- feols(value ~ time + post + time_post, data=dt, vcov="hetero")
  
  dt <- dt %>% mutate(
    fit_obs = predict(mod),
    fit_counterfactual = coef(mod)["(Intercept)"] + coef(mod)["time"]*time
  )
  its_fit <- bind_rows(its_fit, dt)
  
  resid_vec <- residuals(mod)
  dw <- sum(diff(resid_vec)^2)/sum(resid_vec^2)
  coef_tb <- coeftable(mod) %>% as_tibble(rownames="term")
  ci_tb <- confint(mod) %>% as_tibble(rownames="term") %>%
    rename(ci_low=`2.5 %`, ci_high=`97.5 %`)
  its_res <- bind_rows(its_res,
                       left_join(coef_tb,ci_tb,by="term") %>% mutate(staff=ty, dw=round(dw,3)))
}

# 系数整理
its_out <- its_res %>%
  filter(term %in% c("post","time_post")) %>%
  mutate(
    estimate=round(Estimate,2), se=round(`Std. Error`,2),
    ci_low=round(ci_low,2), ci_high=round(ci_high,2),
    sig=case_when(`Pr(>|t|)`<0.001~"***",`Pr(>|t|)`<0.01~"**",
                  `Pr(>|t|)`<0.05~"*",TRUE~""),
    p_sig=paste0(round(`Pr(>|t|)`,4),sig),
    ci_text=paste0("[",ci_low,", ",ci_high,"]"),
    term_label=ifelse(term=="post","level_shift","slope_change")
  ) %>%
  select(staff,term_label,estimate,se,ci_text,p_sig,dw)
print(its_out,n=Inf)
openxlsx::write.xlsx(its_out, file="ITS_gansu_abs_result.xlsx")

######################table S8################
library(tidyverse)
library(fixest)

#=====================1.录入原始数据=====================
df_raw <- tribble(
  ~year,~定西,~兰州,~酒泉,~天水,~武威,~陇南,~平凉,~白银,
  2017,2659,30669,3518,7277,5779,2415,3832,4485,
  2018,3287,31407,3651,8128,6602,1906,4054,4542,
  2019,3871,33282,4065,9466,7510,2485,4376,5261,
  2020,4242,34890,4404,10028,7870,2679,4520,5277,
  2021,4986,38215,5088,11377,9685,3817,5224,5722,
  2022,5212,39216,5388,11401,9768,3899,5517,5743,
  2023,5521,41829,5501,11602,10189,4780,6201,5783,
  2024,5946,45923,5998,13059,10841,5165,6811,5977
)
df_doc_raw <- tribble(
  ~year,~定西,~兰州,~酒泉,~天水,~武威,~陇南,~平凉,~白银,
  2017,814,11305,1188,2158,1843,670,1234,1411,
  2018,999,11307,1198,2260,2017,575,1344,1521,
  2019,1125,11437,1180,2496,2052,606,1337,1478,
  2020,1211,11956,1250,2734,2394,727,1454,1507,
  2021,1461,12976,1434,3152,2854,1143,1697,1757,
  2022,1543,12880,1522,3175,2875,961,1762,1774,
  2023,1721,14202,1571,3416,3037,1128,1907,1818,
  2024,1935,16110,1920,3978,3330,1254,2233,1948
)
df_nurse_raw <- tribble(
  ~year,~定西,~兰州,~酒泉,~天水,~武威,~陇南,~平凉,~白银,
  2017,1202,14217,1535,3648,2903,1163,1695,2099,
  2018,1561,14870,1673,4096,3237,918,1778,2038,
  2019,1870,16448,1954,4851,3861,1226,2035,2568,
  2020,2117,17425,2231,4977,3963,1391,2094,2528,
  2021,2209,19240,2545,5476,4741,1825,2340,2622,
  2022,2422,19508,2641,5439,4846,1905,2432,2699,
  2023,2532,20719,2673,5509,4858,2402,2773,2728,
  2024,2663,22266,2814,6112,5083,2439,3073,2810
)

#=====================2.转为长面板格式=====================
reshape_long <- function(df, type_name){
  df %>%
    pivot_longer(-year, names_to = "city", values_to = "y") %>%
    mutate(type = type_name)
}

df_prep <- bind_rows(
  reshape_long(df_raw, "总医疗人员"),
  reshape_long(df_doc_raw, "执业医师"),
  reshape_long(df_nurse_raw, "护理人员")
) %>%
  group_by(city, type) %>%
  arrange(year) %>%
  mutate(time = row_number()) %>%
  ungroup()

#=====================3.参数设置=====================
policy_years <- c(
  "兰州" = 2022,
  "酒泉" = 2023,
  "定西" = 2023
)
target_cities <- c("兰州","酒泉","定西")
pure_ctrl_cities <- c("天水","武威","陇南","平凉","白银")
type_list <- c("总医疗人员","执业医师","护理人员")
its_het_res <- tibble()

#=====================4.循环建模，使用i()构造交互项，规避#语法报错=====================
#=====================4.循环建模，修复三向交互语法=====================
its_het_res <- tibble()

for(tc in target_cities){
  for(ty in type_list){
    
    # 当前城市对应的干预年份
    policy_year <- policy_years[[tc]]
    
    dt_mod <- df_prep %>%
      filter(
        type == ty,
        city %in% c(tc, pure_ctrl_cities)
      ) %>%
      mutate(
        # 以各处理城市的干预年份为中心
        time = year - policy_year,
        
        post = ifelse(year >= policy_year, 1, 0),
        
        treat = ifelse(city == tc, 1, 0),
        
        treat_time = treat * time,
        
        treat_post = treat * post,
        
        treat_time_post = treat * time * post
      )
    
    mod <- feols(
      y ~ time + post + time:post +
        treat_time + treat_post + treat_time_post | city,
      data = dt_mod,
      vcov = "hetero"
    )
    
    # 提取模型结果
    coef_tb <- coeftable(mod) %>%
      as_tibble(rownames = "term")
    
    ci_tb <- confint(mod) %>%
      as_tibble(rownames = "term") %>%
      rename(
        ci_low = `2.5 %`,
        ci_high = `97.5 %`
      )
    
    temp <- left_join(coef_tb, ci_tb, by = "term") %>%
      mutate(
        treat_city = tc,
        policy_year = policy_year,
        type = ty
      )
    
    its_het_res <- bind_rows(its_het_res, temp)
  }
}

# 检查真实系数名称，此时term固定为 treat_post / treat_time_post
unique(its_het_res$term)
#=====================5.筛选两个核心交互项，整理输出【修复：正则匹配，不硬编码名字】=====================
#=====================5.筛选核心交互项，整理输出=====================
its_het_out <- its_het_res %>%
  filter(term %in% c("treat_post","treat_time_post",'treat_time')) %>%
  mutate(
    estimate = round(Estimate,2),
    se = round(`Std. Error`,2),
    ci_low = round(ci_low,2),
    ci_high = round(ci_high,2),
    #dw_statistic = round(dw_statistic,3),
    sig = case_when(
      `Pr(>|t|)` < 0.001 ~ "***",
      `Pr(>|t|)` < 0.01  ~ "**",
      `Pr(>|t|)` < 0.05  ~ "*",
      TRUE ~ ""
    ),
    p_sig = paste0(round(`Pr(>|t|)`,4), sig),
    ci_text = paste0("[", ci_low, ", ", ci_high, "]"),
    term_label = case_when(
      term == 'treat_time' ~ "Pre-intervention slope difference",
      term == "treat_post" ~ "level_shift",
      term == "treat_time_post" ~ "slope_change"
    )
  ) %>%
  select(treat_city, type, term_label, estimate, se, ci_text, p_sig)

# 控制台查看
its_het_out

library(openxlsx)
write.xlsx(its_het_out, 
           file = "ITS_heterogeneity_pureCtrl_result.xlsx")

write.xlsx(its_het_out, 
           file = "ITS_heterogeneity_pureCtrl_result_jiaohu.xlsx")

#=====================6.kableExtra三线表输出Word=====================
library(kableExtra)

its_het_out %>%
  mutate(
    term_cn = case_when(
      term_label == "level_shift" ~ "水平变化组间差异",
      term_label == "slope_change" ~ "斜率变化组间差异"
    )
  ) %>%
  select(treat_city, type, term_cn, estimate, se, ci_text, p_sig, dw_statistic) %>%
  kbl(
    col.names = c("目标城市","人员类型","效应类型","系数","稳健标准误","95%置信区间","P值","DW统计量"),
    align = "lllrrllr",
    escape = TRUE
  ) %>%
  kable_styling(full_width = FALSE) %>%
  add_header_above(c("扩展ITS‑C：单城市相对纯对照组的政策效应差异" = 8))

###################干预前趋势检验##################
pre_trend_res <- tibble()

for(tc in target_cities){
  for(ty in type_list){
    
    # 获取当前处理城市的干预年份
    policy_year <- policy_years[[tc]]
    
    dt_pre <- df_prep %>%
      filter(
        type == ty,
        city %in% c(tc, pure_ctrl_cities),
        year < policy_year
      ) %>%
      mutate(
        time_pre = year - min(year),
        treat = ifelse(city == tc, 1, 0),
        treat_time = treat * time_pre
      )
    
    mod_pre <- feols(
      y ~ time_pre + treat_time | city,
      data = dt_pre,
      vcov = "hetero"
    )
    
    ct <- coeftable(mod_pre)
    
    est <- ct["treat_time", "Estimate"]
    se  <- ct["treat_time", "Std. Error"]
    p   <- ct["treat_time", "Pr(>|t|)"]
    
    ci <- confint(mod_pre)["treat_time", ]
    
    pre_trend_res <- bind_rows(
      pre_trend_res,
      tibble(
        treat_city = tc,
        policy_year = policy_year,
        type = ty,
        estimate = est,
        se = se,
        ci_low = ci[1],
        ci_high = ci[2],
        p_value = p
      )
    )
  }
}
print(pre_trend_res)

#####################################table S10##################################
library(tidyverse)
library(broom)
library(fixest)

# ===================== 新增：门诊、住院原始数据（7市 2017‑2024） =====================
# 门诊单位：万人次；住院单位：人次
raw_outpatient <- tribble(
  ~year,~兰州,~定西,~天水,~武威,~陇南,~平凉,~白银,
  2017,331.5,205.8,192.5,107.7,230.9,194.8,136.2,
  2018,366.1,214.7,181.0,154.7,250.8,207.1,134.4,
  2019,383.4,216.8,190.3,149.2,173.9,209.0,161.4,
  2020,360.0,189.3,200.0,165.6,159.5,174.9,136.5,
  2021,399.9,216.0,167.4,170.2,157.2,168.8,149.0,
  2022,265.5,196.8,187.5,187.2,155.8,156.3,133.7,
  2023,419.0,250.9,263.56,214.98,198.82,179.2,118.67,
  2024,470.55,276.55,312.61,246.65,190.47,208.72,138.56
)

raw_inpatient <- tribble(
  ~year,~兰州,~定西,~天水,~武威,~陇南,~平凉,~白银,
  2017,126624,153253,79071,64197,74450,105960,44383,
  2018,141927,168750,92409,91450,114098,119390,49875,
  2019,153553,189535,104245,105362,138952,114183,53788,
  2020,146273,160944,106402,101795,125356,88671,43062,
  2021,157707,167335,92490,106795,114238,93731,43618,
  2022,117744,148284,89196,96364,95012,97337,40908,
  2023,214917,231819,185963,117774,138212,135901,60333,
  2024,235963,249708,206615,129525,160385,138099,64149
)

# 转为长格式并合并
df_op_long <- raw_outpatient %>%
  pivot_longer(-year, names_to = "city", values_to = "outpatient")
df_ip_long <- raw_inpatient %>%
  pivot_longer(-year, names_to = "city", values_to = "inpatient")

df_biz <- inner_join(df_op_long, df_ip_long, by = c("year","city"))

# ===================== 计算：2017定基增长率(CITS)、绝对增量 =====================
df_biz <- df_biz %>%
  arrange(city, year) %>%
  group_by(city) %>%
  mutate(
    base_op = outpatient[year == 2017],
    base_ip = inpatient[year == 2017],
    # CITS：相对于2017定基增长率 %
    cits_outpatient = (outpatient - base_op) / base_op * 100,
    cits_inpatient  = (inpatient - base_ip) / base_ip * 100,
    # 绝对增量（较2017）
    delta_abs_op = outpatient - base_op,
    delta_abs_ip = inpatient - base_ip
  ) %>% ungroup()

# 长格式用于绘图
df_biz_long_cits <- df_biz %>%
  select(year, city, cits_outpatient, cits_inpatient) %>%
  pivot_longer(cols = c(cits_outpatient, cits_inpatient),
               names_to = "indicator", values_to = "value") %>%
  mutate(indicator = factor(indicator,
                            levels = c("cits_outpatient","cits_inpatient"),
                            labels = c("Outpatient","Inpatient")))

df_biz_long_delta <- df_biz %>%
  select(year, city, delta_abs_op, delta_abs_ip) %>%
  pivot_longer(cols = c(delta_abs_op, delta_abs_ip),
               names_to = "indicator", values_to = "value") %>%
  mutate(indicator = factor(indicator,
                            levels = c("delta_abs_op","delta_abs_ip"),
                            labels = c("Outpatient","Inpatient")))

# ===================== 图1：CITS定基增长率折线图（7城市，分面，SCI风格） =====================
city_pal <- c("兰州"="#2E86AB","定西"="#A23B72","天水"="#F18F01",
              "武威"="#6A994E","陇南"="#E63946","平凉"="#457B9D","白银"="#9C6644")

p_cits <- ggplot(df_biz_long_cits, aes(x = year, y = value, color = city, group = city)) +
  geom_line(linewidth = 1.0, alpha = 0.9) +
  geom_point(size = 2.2, alpha = 0.95) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.5) +
  facet_wrap(~indicator, ncol = 2, scales = "free_y") +
  scale_x_continuous(name = "Years", breaks = 2017:2024, expand = expansion(mult = c(0.02,0.02))) +
  scale_y_continuous(name = "Percentage change relative to 2017(%)", expand = expansion(mult = c(0.12,0.12))) +
  scale_color_manual(values = city_pal, name = "City") +
  labs(title = "7市门诊住院2017定基增长率(CITS) 2017‑2024") +
  theme_bw(base_family = "Arial", base_size = 10) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 12, face = "bold", margin = margin(b=12)),
    strip.text = element_text(size = 10, face = "bold", family = "Arial"),
    axis.title = element_text(size = 10, family = "Arial"),
    axis.text = element_text(size = 9, family = "Arial"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(linetype="dashed", color="gray90", linewidth=0.5),
    panel.border = element_blank(),
    axis.line = element_line(color="black", linewidth=0.8),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_text(size=9, face="bold", family="Arial"),
    legend.text = element_text(size=9, family="Arial"),
    panel.spacing = unit(1,"cm")
  )

print(p_cits)
ggsave("CITS_7市定基增长率.png", p_cits, width = 14, height = 6, dpi = 300)
ggsave("CITS_7市定基增长率.tiff", p_cits, width = 14, height = 6, dpi = 600, compression = "lzw")
outname_base <- "CITS_7市定基增长率"
w <- 12
h <- 6
cairo_pdf(paste0(outname_base, ".pdf"), width = w, height = h, family = "Arial")
print(p_cits)
dev.off()
# ===================== 图2：绝对增量折线图（较2017） =====================
p_delta_abs <- ggplot(df_biz_long_delta, aes(x = year, y = value, color = city, group = city)) +
  geom_line(linewidth = 1.0, alpha = 0.9) +
  geom_point(size = 2.2, alpha = 0.95) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.5) +
  facet_wrap(~indicator, ncol = 2, scales = "free_y") +
  scale_x_continuous(name = "年份", breaks = 2017:2024, expand = expansion(mult = c(0.02,0.02))) +
  scale_y_continuous(name = "较2017年绝对增量", expand = expansion(mult = c(0.12,0.12))) +
  scale_color_manual(values = city_pal, name = "城市") +
  labs(title = "7市门诊住院较2017绝对增量 2017‑2024") +
  theme_bw(base_family = "SimSun", base_size = 10) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 12, face = "bold", margin = margin(b=12)),
    strip.text = element_text(size = 10, face = "bold", family = "SimSun"),
    axis.title = element_text(size = 10, family = "SimSun"),
    axis.text = element_text(size = 9, family = "SimSun"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(linetype="dashed", color="gray90", linewidth=0.5),
    panel.border = element_blank(),
    axis.line = element_line(color="black", linewidth=0.8),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_text(size=9, face="bold", family="SimSun"),
    legend.text = element_text(size=9, family="SimSun"),
    panel.spacing = unit(1,"cm")
  )

print(p_delta_abs)
ggsave("绝对增量_7市.png", p_delta_abs, width = 14, height = 6, dpi = 300)
ggsave("绝对增量_7市.tiff", p_delta_abs, width = 14, height = 6, dpi = 600, compression = "lzw")

# 输出业务量计算结果csv
write_csv(df_biz, "7市门诊住院_CITS_绝对增量.csv")

###########################数据结构####################
# 转为长格式并合并
df_op <- raw_outpatient %>% pivot_longer(-year, names_to = "city", values_to = "outpatient")
df_ip <- raw_inpatient  %>% pivot_longer(-year, names_to = "city", values_to = "inpatient")
df <- inner_join(df_op, df_ip, by = c("year","city"))
df <- df %>%
  mutate(
    #outpatient = outpatient / 10000,
    inpatient = inpatient / 10000
  )

# ===================== 参数设定 =====================
treat_cities <- c("兰州","定西")     # 处理城市
ctrl_cities  <- c("天水","武威","陇南","平凉","白银")  # 纯对照组
shock_year   <- 2023                 # 冲击年份

# 构建面板数据：time连续、post、treat_post、treat_time_post
df_panel <- df %>%
  group_by(city) %>%
  arrange(year) %>%
  #mutate(time = row_number()) %>%    # 2017=1,...,2024=8
  ungroup() %>%
  mutate(
    time = year - shock_year,
    post          = ifelse(year >= shock_year, 1, 0),          # 政策后
    treat         = ifelse(city %in% treat_cities, 1, 0),      # 处理组
    treat_post    = treat * post,                               # 水平跳变（组间差异）
    treat_time_post = treat * time * post                       # 斜率变化（组间差异）
  )

# 指标向量（门诊万人次、住院人次）
outcomes <- c("outpatient","inpatient")

# ===================== ITS-C 主回归 =====================
# 模型：value ~ time + post + time:post + treat_post + treat_time_post | city
# 其中 time:post 反映对照组自身斜率变化；treat_post / treat_time_post 为处理组相对对照组的额外效应
run_itsc <- function(tc, outcome) {
  dt <- df_panel %>%
    filter(city %in% c(tc, ctrl_cities))
  
  mod <- feols(
    as.formula(paste(outcome, "~ time + post + time:post + treat_post + treat_time_post | city")),
    data = dt, vcov = NW(lag = 1) ~ city + year
  )
  
  # DW统计量（自相关检验）
  resid_vec <- residuals(mod)
  dw <- sum(diff(resid_vec)^2) / sum(resid_vec^2)
  
  coef_tb <- coeftable(mod) %>% as_tibble(rownames = "term")
  ci_tb   <- confint(mod) %>% as_tibble(rownames = "term") %>%
    rename(ci_low = `2.5 %`, ci_high = `97.5 %`)
  
  left_join(coef_tb, ci_tb, by = "term") %>%
    mutate(treat_city = tc, outcome = outcome, dw = dw)
}

itsc_res <- bind_rows(
  map_dfr(treat_cities, ~run_itsc(.x, "outpatient")),
  map_dfr(treat_cities, ~run_itsc(.x, "inpatient"))
)

# 结果整理
# 结果整理，完全参考你给的its_table范式
itsc_out <- itsc_res %>%
  filter(term %in% c("treat_time", "treat_post", "treat_time_post")) %>%
  mutate(
    指标 = if_else(outcome == "outpatient", "门诊量", "住院量"),
    效应 = case_when(
      term == "treat_time" ~ "干预前斜率差异(pre-intervention slope difference)",
      term == "treat_post" ~ "水平跳变(level shift)",
      term == "treat_time_post" ~ "斜率变化(slope change)"
    ),
    系数 = round(Estimate, 3),
    稳健标准误 = round(`Std. Error`, 3),
    CI_low = round(ci_low, 3),
    CI_high = round(ci_high, 3),
    `95%CI` = paste0("[", CI_low, ", ", CI_high, "]"),
    P值 = round(`Pr(>|t|)`, 4),
    sig = case_when(
      `Pr(>|t|)` < 0.001 ~ "***",
      `Pr(>|t|)` < 0.01  ~ "**",
      `Pr(>|t|)` < 0.05  ~ "*",
      `Pr(>|t|)` < 0.1   ~ ".",
      TRUE ~ ""
    ),
    DW = round(dw, 3)
  ) %>%
  select(
    处理城市 = treat_city,
    指标,
    效应,
    系数,
    稳健标准误,
    `95%CI`,
    P值,
    sig,
    DW
  )
cat("\n===== ITS‑C 受控间断时间序列结果 兰州/定西 vs 对照组 断点2023 =====\n")
print(itsc_out, n = Inf)
writexl::write_xlsx(itsc_out, "ITS‑C_门诊住院_兰州定西_断点2023_万人单位.xlsx")



cat("===================== ITS-C 结果（兰州/定西 vs 纯对照组，断点2023） =====================\n")
print(itsc_out, n = Inf)
write_csv(itsc_out, "ITS-C_门诊住院_兰州定西_断点2023.csv")

# ===================== 平行趋势检验（政策前 2017-2022，兰州/定西 vs 对照组） =====================
run_pretest <- function(tc, outcome) {
  dt <- df_panel %>%
    filter(year < shock_year, city %in% c(tc, ctrl_cities)) %>%
    mutate(treat_d = ifelse(city == tc, 1, 0))
  # 用 time:treat_d 交互检验政策前趋势是否平行
  mod <- lm(as.formula(paste(outcome, "~ time + treat_d + time:treat_d")), data = dt)
  td <- broom::tidy(mod)
  tibble(
    处理城市 = tc,
    指标 = recode(outcome, !!!ind_label),
    政策前区间 = "2017-2022",
    趋势差系数 = round(td$estimate[td$term=="time:treat_d"], 3),
    P值 = round(td$p.value[td$term=="time:treat_d"], 4),
    结论 = ifelse(td$p.value[td$term=="time:treat_d"] > 0.05, "平行(P>0.05)", "不平行(P<0.05)")
  )
}

pretest_res <- bind_rows(
  map_dfr(treat_cities, ~run_pretest(.x, "outpatient")),
  map_dfr(treat_cities, ~run_pretest(.x, "inpatient"))
)
cat("\n===================== 政策前平行趋势检验 =====================\n")
print(pretest_res, n = Inf)

########################修改模型#############
df_panel <- df %>%
  group_by(city) %>%
  arrange(year) %>%
  #mutate(time = row_number()) %>%    # 2017=1,...,2024=8
  ungroup() %>%
  mutate(
    time = year - shock_year,
    post          = ifelse(year >= shock_year, 1, 0),          # 政策后
    treat         = ifelse(city %in% treat_cities, 1, 0),      # 处理组
    treat_time = treat * time,
    treat_post    = treat * post,                               # 水平跳变（组间差异）
    treat_time_post = treat * time * post                       # 斜率变化（组间差异）
  )

# 指标向量（门诊万人次、住院人次）
outcomes <- c("outpatient","inpatient")

# ===================== ITS-C 主回归 =====================
# 模型：value ~ time + post + time:post + treat_post + treat_time_post | city
# 其中 time:post 反映对照组自身斜率变化；treat_post / treat_time_post 为处理组相对对照组的额外效应
run_itsc <- function(tc, outcome) {
  dt <- df_panel %>%
    filter(city %in% c(tc, ctrl_cities))
  
  mod <- feols(
    as.formula(paste(outcome, "~ time + post + time:post + treat_time + treat_post + treat_time_post | city")),
    data = dt, vcov = NW(lag = 1) ~ city + year
  )
  
  # DW统计量（自相关检验）
  resid_vec <- residuals(mod)
  dw <- sum(diff(resid_vec)^2) / sum(resid_vec^2)
  
  coef_tb <- coeftable(mod) %>% as_tibble(rownames = "term")
  ci_tb   <- confint(mod) %>% as_tibble(rownames = "term") %>%
    rename(ci_low = `2.5 %`, ci_high = `97.5 %`)
  
  left_join(coef_tb, ci_tb, by = "term") %>%
    mutate(treat_city = tc, outcome = outcome, dw = dw)
}

itsc_res <- bind_rows(
  map_dfr(treat_cities, ~run_itsc(.x, "outpatient")),
  map_dfr(treat_cities, ~run_itsc(.x, "inpatient"))
)

# 结果整理
# 结果整理，完全参考你给的its_table范式
itsc_out <- itsc_res %>%
  filter(term %in% c("treat_time", "treat_post", "treat_time_post")) %>%
  mutate(
    指标 = if_else(outcome == "outpatient", "门诊量", "住院量"),
    效应 = case_when(
      term == "treat_time" ~ "干预前斜率差异(pre-intervention slope difference)",
      term == "treat_post" ~ "水平跳变(level shift)",
      term == "treat_time_post" ~ "斜率变化(slope change)"
    ),
    系数 = round(Estimate, 3),
    稳健标准误 = round(`Std. Error`, 3),
    CI_low = round(ci_low, 3),
    CI_high = round(ci_high, 3),
    `95%CI` = paste0("[", CI_low, ", ", CI_high, "]"),
    P值 = round(`Pr(>|t|)`, 4),
    sig = case_when(
      `Pr(>|t|)` < 0.001 ~ "***",
      `Pr(>|t|)` < 0.01  ~ "**",
      `Pr(>|t|)` < 0.05  ~ "*",
      `Pr(>|t|)` < 0.1   ~ ".",
      TRUE ~ ""
    ),
    DW = round(dw, 3)
  ) %>%
  select(
    处理城市 = treat_city,
    指标,
    效应,
    系数,
    稳健标准误,
    `95%CI`,
    P值,
    sig,
    DW
  )

cat("\n===== ITS‑C 受控间断时间序列结果 兰州/定西 vs 对照组 断点2023 =====\n")
print(itsc_out, n = Inf)
writexl::write_xlsx(itsc_out, "ITS‑C_门诊住院_兰州定西_断点2023_平行检验.xlsx")

#################################table S9###############################
library(tidyverse)
library(fixest)

raw_df <- tribble(
  ~year, ~定西, ~兰州, ~天水, ~白银, ~武威, ~平凉, ~陇南,
  2018, 1548, 3446, 1614, 1033, 1454, 1529, 1052,
  2019, 1659, 3283, 1616, 1082, 1453, 1576, 1360,
  2020, 1809, 3418, 1873, 1148, 1512, 1567, 1455,
  2021, 1954, 3541, 1952, 1255, 1466, 1816, 1623,
  2022, 2061, 3499, 2103, 1249, 1452, 1946, 1628,
  2023, 2358, 3987, 2420, 1283, 1532, 2145, 1848,
  2024, 2804, 5052, 2992, 1556, 1769, 2465, 2325
)

panel_df <- raw_df %>%
  pivot_longer(cols = c(定西,兰州,天水,白银,武威,平凉,陇南),
               names_to = "city", values_to = "y") %>%
  arrange(city, year)

ctrl_cities <- c("天水","白银","武威","平凉","陇南")
######################修改模型############################
dt_lz <- panel_df %>%
  filter(city %in% c("兰州", ctrl_cities)) %>%
  mutate(
    policy_yr = 2023L,
    time = year - policy_yr,
    post = ifelse(year >= policy_yr, 1L, 0L),
    time_post = time * post,
    treat = ifelse(city == "兰州", 1L, 0L),
    treat_time = treat * time,
    treat_post = treat * post,
    treat_time_post = treat * time_post
  )

mod_lz_extended <- feols(
  y ~ time + post + time_post +
    treat_time + treat_post + treat_time_post | city,
  data = dt_lz,
  vcov = "hetero"
)

summary(mod_lz_extended)
###############定西####################
dt_dx <- panel_df %>%
  filter(city %in% c("定西", ctrl_cities)) %>%
  mutate(
    policy_yr = 2023L,
    time = year - policy_yr,
    post = ifelse(year >= policy_yr, 1L, 0L),
    time_post = time * post,
    treat = ifelse(city == "定西", 1L, 0L),
    treat_time = treat * time,
    treat_post = treat * post,
    treat_time_post = treat * time_post
  )

mod_dx_extended <- feols(
  y ~ time + post + time_post +
    treat_time + treat_post + treat_time_post | city,
  data = dt_dx,
  vcov = "hetero"
)

summary(mod_dx_extended)

# ==============================
# 1. 合并模型对象
# ==============================

model_list <- list(
  "兰州" = mod_lz_extended,
  "定西" = mod_dx_extended
)

policy_years <- c(
  "兰州" = 2023L,
  "定西" = 2023L
)

cits_results <- tibble()

# ==============================
# 2. 循环提取回归系数和95%CI
# ==============================

for (tc in names(model_list)) {
  
  mod <- model_list[[tc]]
  
  coef_tb <- coeftable(mod) %>%
    as_tibble(rownames = "term")
  
  ci_tb <- confint(mod, vcov = vcov(mod)) %>%
    as_tibble(rownames = "term") %>%
    rename(
      ci_low = `2.5 %`,
      ci_high = `97.5 %`
    )
  
  temp <- left_join(coef_tb, ci_tb, by = "term") %>%
    mutate(
      treat_city = tc,
      policy_year = policy_years[[tc]]
    )
  
  cits_results <- bind_rows(cits_results, temp)
}

# ==============================
# 3. 提取核心结果
# ==============================

cits_out <- cits_results %>%
  filter(
    term %in% c(
      "treat_time",
      "treat_post",
      "treat_time_post"
    )
  ) %>%
  mutate(
    estimate = round(Estimate, 3),
    se = round(`Std. Error`, 3),
    ci_low = round(ci_low, 3),
    ci_high = round(ci_high, 3),
    
    p_value = `Pr(>|t|)`,
    
    sig = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ ""
    ),
    
    p_sig = ifelse(
      p_value < 0.001,
      paste0("<0.001", sig),
      paste0(sprintf("%.3f", p_value), sig)
    ),
    
    ci_text = paste0(
      "[", ci_low, ", ", ci_high, "]"
    ),
    
    term_label = case_when(
      term == "treat_time" ~ "pretrend_difference",
      term == "treat_post" ~ "level_shift",
      term == "treat_time_post" ~ "slope_change"
    )
  ) %>%
  select(
    treat_city,
    policy_year,
    term_label,
    estimate,
    se,
    ci_text,
    p_sig
  ) %>%
  arrange(
    factor(treat_city, levels = c("兰州", "定西")),
    factor(
      term_label,
      levels = c(
        "pretrend_difference",
        "level_shift",
        "slope_change"
      )
    )
  )

print(cits_out)

openxlsx::write.xlsx(cits_out,"CITS analysis for traditional Chinese medicine practitioners in Lanzhou and Dingxi.xlsx")


##############################table S11###############################

library(tidyverse)
library(fixest)
library(broom)

# ===================== 数据录入（6市：酒泉 + 对照组，2017-2024） =====================
# 处理城市：酒泉；对照组：天水、武威、陇南、平凉、白银
# 单位：门诊/手术=人次；住院=人次
raw_op <- tribble(
  ~year,~酒泉,~天水,~武威,~陇南,~平凉,~白银,
  2017,2791839,4517869,2866380,3126869,3613373,2286895,
  2018,2951639,4665178,3289226,3563436,3726601,2472740,
  2019,2916334,5238810,3311140,3728516,3843147,2562867,
  2020,2489076,4622489,3219004,3551826,3287227,2332186,
  2021,2661520,4215821,3416260,3648040,3164616,2886028,
  2022,2417514,3782607,3300490,3622634,3400931,2648537,
  2023,2951993,4850446,3695534,4583268,3654408,3211651,
  2024,3073150,5142498,3976960,4670097,3813454,3239254
  
)
raw_ip <- tribble(
  ~year,~酒泉,~天水,~武威,~陇南,~平凉,~白银,
  2017,162359,285023,214274,227113,282061,175762,
  2018,173848,306032,250140,273870,309301,200372,
  2019,183578,325275,266547,312133,322782,212512,
  2020,165574,268026,243583,267824,264752,167338,
  2021,160279,254975,242307,247169,271283,163643,
  2022,158459,245193,225964,222719,278875,157349,
  2023,204334,351260,295269,303516,368762,226839,
  2024,208060,381988,305507,327858,374550,232598
)
raw_sx <- tribble(
  ~year,~酒泉,~天水,~武威,~陇南,~平凉,~白银,
  2017,28043,52104,35711,32074,38772,23191,
  2018,23783,54609,37788,36341,46730,25771,
  2019,24996,59333,40369,40953,55791,28943,
  2020,31103,51853,44832,40839,57199,28804,
  2021,32001,60596,50317,38620,46010,34453,
  2022,33100,52650,59005,37227,41770,29459,
  2023,39251,62398,49315,48787,78347,36713,
  2024,41304,78134,60060,70732,66290,43368
)

to_long <- function(dat, varname) dat %>% pivot_longer(-year, names_to = "city", values_to = varname)
df <- inner_join(
  inner_join(to_long(raw_op,"outpatient"), to_long(raw_ip,"inpatient"), by=c("year","city")),
  to_long(raw_sx,"surgery"), by=c("year","city")
)

# ===================== 计算CITS(2017定基%)与绝对增量 =====================
df <- df %>%
  arrange(city, year) %>%
  group_by(city) %>%
  mutate(
    base_op = outpatient[year==2017], base_ip = inpatient[year==2017], base_sx = surgery[year==2017],
    outpatient_1k = outpatient / 10000,
    inpatient_1k  = inpatient / 10000,
    surgery_1k    = surgery / 10000,
    cits_op = (outpatient - base_op)/base_op*100,
    cits_ip = (inpatient  - base_ip)/base_ip*100,
    cits_sx = (surgery    - base_sx)/base_sx*100,
    dlt_op  = outpatient - base_op,
    dlt_ip  = inpatient  - base_ip,
    dlt_sx  = surgery    - base_sx
  ) %>% ungroup()

# ===================== 折线图函数（酒泉加粗突出） =====================
# 酒泉红加粗，对照组灰色细线
plot_biz <- function(dat_long, ylab, title, fname){
  # 酒泉红加粗突出；其余城市各自不同颜色、细线
  city_pal <- c("酒泉"="#D62728","天水"="#1F77B4","武威"="#FF7F0E",
                "陇南"="#2CA02C","平凉"="#9467BD","白银"="#8C564B")
  lw_map <- c("酒泉"=1.8,"天水"=0.8,"武威"=0.8,"陇南"=0.8,"平凉"=0.8,"白银"=0.8)
  pt_map <- c("酒泉"=3.2,"天水"=2.0,"武威"=2.0,"陇南"=2.0,"平凉"=2.0,"白银"=2.0)
  legend_order <- c("酒泉","天水","武威","陇南","平凉","白银")
  
  p <- ggplot(dat_long, aes(x=year, y=value, color=city, group=city)) +
    geom_line(aes(linewidth=city), alpha=0.9) +
    geom_point(aes(size=city), alpha=0.95) +
    geom_vline(xintercept=2023, linetype="dashed", color="#D62728", linewidth=0.7, alpha=0.7) +
    facet_wrap(~indicator, ncol=3, scales="free_y") +        # 改为3列单行，所有面板都显示X轴
    scale_color_manual(values=city_pal, breaks=legend_order) +
    scale_linewidth_manual(values=lw_map,  guide="none") +
    scale_size_manual(values=pt_map,     guide="none") +
    scale_x_continuous(name="Years", breaks=2017:2024, expand=expansion(mult=c(0.02,0.02))) +
    scale_y_continuous(name=ylab, expand=expansion(mult=c(0.1,0.15))) +
    labs(title=title, caption="红色加粗线=酒泉；虚线=2023年冲击") +
    theme_bw(base_family="Arial", base_size=10) +
    theme(
      plot.title=element_text(hjust=0.5,size=12,face="bold",margin=margin(b=12)),
      plot.caption=element_text(size=8,color="gray30"),
      strip.text=element_text(size=10,face="bold",family="Arial"),
      axis.title=element_text(size=10,family="Arial"),
      axis.text=element_text(size=9,family="Arial"),
      axis.text.x=element_text(angle=0),
      panel.grid.major.x=element_blank(),
      panel.grid.minor=element_blank(),
      panel.grid.major.y=element_line(linetype="dashed",color="gray90",linewidth=0.5),
      panel.border=element_blank(),
      axis.line=element_line(color="black",linewidth=0.8),
      legend.position="bottom",
      legend.box="horizontal",
      legend.title=element_text(size=9,face="bold",family="SimSun"),
      legend.text=element_text(size=9,family="SimSun"),
      panel.spacing=unit(1.5,"cm")
    )
  print(p)
  ggsave(paste0(fname,".png"), p, width=18, height=5, dpi=300)   # 加宽适配三列
  ggsave(paste0(fname,".tiff"), p, width=18, height=5, dpi=600, compression="lzw")
  
}


# 三种指标长格式
mk_long <- function(df, cols, labels){
  df %>%
    select(year, city, all_of(cols)) %>%
    pivot_longer(cols=all_of(cols), names_to="indicator", values_to="value") %>%
    mutate(indicator=factor(indicator, levels=cols, labels=labels))
}

# 图1：原始值折线
df_raw_long <- mk_long(df, c("outpatient","inpatient","surgery"),
                       c("Outpatient","Inpatient","Surgical Volume"))
plot_biz(df_raw_long, "Volume", "Trend of outpatient, inpatient and surgical volume", "酒泉_原始业务量")

# 图2：CITS 2017定基增长率
df_cits_long <- mk_long(df, c("cits_op","cits_ip","cits_sx"),
                        c("Outpatient","Inpatient","Surgical Volume"))
plot_biz(df_cits_long, "Volume", "Trend of outpatient, inpatient and surgical volume", "酒泉_CITS定基增长率")
df_cits_long <- mk_long(df, c("cits_op","cits_ip","cits_sx"),
                        c("Outpatient","Inpatient","Surgical Volume"))

outname_base <- "酒泉与对照市2017定基增长率(CITS)(2017-2024)"
w <- 12
h <- 6

cairo_pdf(paste0(outname_base, ".pdf"), width = w, height = h, family = "Arial")
plot_biz(df_cits_long, "Percentage Change Relative to 2017 (%)", "Inpatient discharges and surgeries in Jiuquan compared with other regions", "酒泉_CITS定基增长率")
dev.off()

# 图3：绝对增量
df_dlt_long <- mk_long(df, c("dlt_op","dlt_ip","dlt_sx"),
                       c("门诊-绝对增量","住院-绝对增量","手术-绝对增量"))
plot_biz(df_dlt_long, "较2017年绝对增量", "酒泉与对照市较2017绝对增量(2017-2024)", "酒泉_绝对增量")

# ===================== ITS-C 回归（酒泉 vs 对照组，断点2023） =====================
treat_city <- "酒泉"
ctrl_cities <- c("天水","武威","陇南","平凉","白银")
shock_year <- 2023

df_panel <- df %>%
  group_by(city) %>% arrange(year) %>% mutate(time=row_number()) %>% ungroup() %>%
  mutate(
    time = year - shock_year,
    post = ifelse(year >= shock_year, 1, 0),
    treat = ifelse(city == treat_city, 1, 0),
    treat_post = treat*post,
    treat_time_post = treat*time*post
  )

outcomes <- c("outpatient_1k","inpatient_1k","surgery_1k")
ind_label <- c(
  outpatient_1k = "门诊量",
  inpatient_1k  = "住院量",
  surgery_1k    = "手术量"
)

run_itsc <- function(outcome){
  dt <- df_panel %>% filter(city %in% c(treat_city, ctrl_cities))
  mod <- feols(as.formula(paste(outcome, "~ time + post + time:post + treat_post + treat_time_post | city")),
               data=dt, vcov="hetero")
  dw <- sum(diff(residuals(mod))^2)/sum(residuals(mod)^2)
  coef_tb <- coeftable(mod) %>% as_tibble(rownames="term")
  ci_tb <- confint(mod) %>% as_tibble(rownames="term") %>% rename(ci_low=`2.5 %`, ci_high=`97.5 %`)
  left_join(coef_tb, ci_tb, by="term") %>%
    mutate(outcome=outcome, dw=dw, treat_city_name = treat_city)
}

itsc_res <- map_dfr(outcomes, run_itsc)

itsc_out <- itsc_res %>%
  filter(term %in% c("treat_post","treat_time_post")) %>%
  mutate(
    处理城市 = treat_city,
    指标 = if_else(outcome=="outpatient_1k","门诊量", if_else(outcome=="inpatient_1k","住院量","手术量")),
    效应 = if_else(term=="treat_post","水平跳变(level shift)","斜率变化Δ(slope change)"),
    系数 = round(Estimate,3),
    稳健标准误 = round(`Std. Error`,3),
    `95%CI` = paste0("[", round(ci_low,3), ", ", round(ci_high,3), "]"),
    P值 = round(`Pr(>|t|)`,4),
    sig = case_when(`Pr(>|t|)`<0.001~"***", `Pr(>|t|)`<0.01~"**", `Pr(>|t|)`<0.05~"*", `Pr(>|t|)`<0.1~".", TRUE~""),
    DW = round(dw,3)
  ) %>%
  select(处理城市, 指标, 效应, 系数, 稳健标准误, `95%CI`, P值, sig, DW)

library(writexl)
cat("\n===== ITS-C 受控间断时间序列 酒泉 vs 对照组 断点2023 =====\n")
print(itsc_out, n=Inf)
write_xlsx(itsc_out, "ITS-C_酒泉_门诊住院手术_断点2023.xlsx")

# ===================== 平行趋势检验（2017-2022） =====================
run_pretest <- function(outcome){
  dt <- df_panel %>% filter(year < shock_year, city %in% c(treat_city, ctrl_cities)) %>%
    mutate(treat_d = ifelse(city==treat_city,1,0))
  mod <- lm(as.formula(paste(outcome, "~ time + treat_d + time:treat_d")), data=dt)
  td <- tidy(mod)
  tibble(
    指标 = if_else(outcome=="outpatient","门诊量", if_else(outcome=="inpatient","住院量","手术量")),
    政策前区间 = "2017-2022",
    趋势差系数 = round(td$estimate[td$term=="time:treat_d"],3),
    P值 = round(td$p.value[td$term=="time:treat_d"],4),
    结论 = ifelse(td$p.value[td$term=="time:treat_d"]>0.05, "平行(P>0.05)", "不平行(P<0.05)")
  )
}
pretest_res <- map_dfr(outcomes, run_pretest)
cat("\n===== ITS-C 政策前平行趋势检验 2017-2022 =====\n")
print(pretest_res, n=Inf)


# ===================== ITS-C 拓展回归（酒泉 vs 对照组，断点2023） =====================
treat_city <- "酒泉"
ctrl_cities <- c("天水","武威","陇南","平凉","白银")
shock_year <- 2023

df_panel <- df %>%
  group_by(city) %>% arrange(year) %>% mutate(time=row_number()) %>% ungroup() %>%
  mutate(
    time = year - shock_year,
    post = ifelse(year >= shock_year, 1, 0),
    treat = ifelse(city == treat_city, 1, 0),
    treat_time = treat * time,
    treat_post = treat*post,
    treat_time_post = treat*time*post
  )

outcomes <- c("outpatient_1k","inpatient_1k","surgery_1k")
ind_label <- c(
  outpatient_1k = "门诊量",
  inpatient_1k  = "住院量",
  surgery_1k    = "手术量"
)

run_itsc <- function(outcome){
  dt <- df_panel %>% filter(city %in% c(treat_city, ctrl_cities))
  mod <- feols(as.formula(paste(outcome, "~ time + post + time:post + treat_time + treat_post + treat_time_post | city")),
               data=dt, vcov= NW(lag = 1) ~ city + year ) #"hetero"
  dw <- sum(diff(residuals(mod))^2)/sum(residuals(mod)^2)
  coef_tb <- coeftable(mod) %>% as_tibble(rownames="term")
  ci_tb <- confint(mod) %>% as_tibble(rownames="term") %>% rename(ci_low=`2.5 %`, ci_high=`97.5 %`)
  left_join(coef_tb, ci_tb, by="term") %>%
    mutate(outcome=outcome, dw=dw, treat_city_name = treat_city)
}

itsc_res <- map_dfr(outcomes, run_itsc)

itsc_out <- itsc_res %>%
  filter(term %in% c("treat_post","treat_time_post")) %>%
  mutate(
    处理城市 = treat_city,
    指标 = if_else(outcome=="outpatient_1k","门诊量", if_else(outcome=="inpatient_1k","住院量","手术量")),
    效应 = if_else(term=="treat_post","水平跳变(level shift)","斜率变化Δ(slope change)"),
    系数 = round(Estimate,3),
    稳健标准误 = round(`Std. Error`,3),
    `95%CI` = paste0("[", round(ci_low,3), ", ", round(ci_high,3), "]"),
    P值 = round(`Pr(>|t|)`,3),
    sig = case_when(`Pr(>|t|)`<0.001~"***", `Pr(>|t|)`<0.01~"**", `Pr(>|t|)`<0.05~"*", `Pr(>|t|)`<0.1~".", TRUE~""),
    DW = round(dw,3)
  ) %>%
  select(处理城市, 指标, 效应, 系数, 稳健标准误, `95%CI`, P值, sig, DW)

library(writexl)
cat("\n===== ITS-C 受控间断时间序列 酒泉 vs 对照组 断点2023 =====\n")
print(itsc_out, n=Inf)
write_xlsx(itsc_out, "ITS-C_酒泉_门诊住院手术_断点2023_加入趋势.xlsx")
##################################part 更改画图函数###########################
#####################Fig3############################
##################城市每千人######################
# ====================== 1. CITS模型设置 ======================
library(tidyverse)
library(fixest)
library(ggbreak)
library(openxlsx)
library(kableExtra)

# ====================== 1.原始数据 ======================
df_raw <- tribble(
  ~city,~year,~卫技,~执业助理医师,~执业医师,~注册护士,
  "甘肃",2016,5.18,2.04,1.65,1.94,
  "甘肃",2017,5.62,2.15,1.74,2.23,
  "甘肃",2018,5.93,2.25,1.82,2.42,
  "甘肃",2019,6.76,2.38,1.90,3.00,
  "甘肃",2020,7.55,2.65,2.15,3.41,
  "甘肃",2021,8.08,2.84,2.33,3.68,
  "甘肃",2022,8.32,2.90,2.40,3.80,
  "甘肃",2023,8.95,3.16,2.65,4.07,
  "甘肃",2024,9.86,3.67,3.01,4.41,
  "甘肃",2025,NA,3.89,3.23,4.57,
  
  "兰州",2017,9.45,3.67,3.35,4.30,
  "兰州",2018,9.80,3.72,3.40,4.56,
  "兰州",2019,10.48,3.78,3.48,5.09,
  "兰州",2020,9.52,3.41,3.15,4.70,
  "兰州",2021,10.23,3.66,3.37,5.12,
  "兰州",2022,11.02,3.85,3.54,5.46,
  "兰州",2023,11.70,4.15,3.87,5.77,
  "兰州",2024,11.77,4.38,4.03,5.68,
  "兰州",2025,NA,4.93,4.52,6.43,
  
  "酒泉",2017,7.28,2.72,2.24,3.05,
  "酒泉",2018,7.64,2.76,2.24,3.35,
  "酒泉",2019,8.34,2.91,2.33,3.74,
  "酒泉",2020,8.92,3.03,2.41,4.13,
  "酒泉",2021,9.20,3.12,2.54,4.28,
  "酒泉",2022,9.55,3.28,2.74,4.34,
  "酒泉",2023,10.07,3.42,2.87,4.58,
  "酒泉",2024,10.73,3.94,3.25,4.74,
  "酒泉",2025,NA,4.12,3.40,4.79,
  
  "定西",2017,4.11,1.70,1.23,1.48,
  "定西",2018,4.34,1.82,1.35,1.61,
  "定西",2019,5.10,2.00,1.47,2.06,
  "定西",2020,6.04,2.36,1.78,2.51,
  "定西",2021,6.68,2.51,1.92,2.83,
  "定西",2022,7.10,2.68,2.10,3.04,
  "定西",2023,7.94,2.98,2.42,3.41,
  "定西",2024,8.80,3.47,2.74,3.71,
  "定西",2025,NA,3.91,3.17,4.07,
  
  "天水",2017,4.22,1.51,1.19,1.67,
  "天水",2018,4.60,1.63,1.27,1.87,
  "天水",2019,5.48,1.78,1.39,2.51,
  "天水",2020,6.80,2.21,1.73,3.14,
  "天水",2021,6.95,2.30,1.83,3.23,
  "天水",2022,7.06,2.34,1.88,3.26,
  "天水",2023,7.42,2.54,2.10,3.38,
  "天水",2024,8.48,3.15,2.49,3.75,
  "天水",2025,NA,3.31,2.66,3.84,
  
  "武威",2017,5.81,2.03,1.72,2.65,
  "武威",2018,6.63,2.32,1.93,3.06,
  "武威",2019,7.31,2.47,1.92,3.46,
  "武威",2020,9.50,3.37,2.71,4.47,
  "武威",2021,9.91,3.48,2.83,4.74,
  "武威",2022,10.09,3.52,2.87,4.83,
  "武威",2023,10.52,3.69,3.05,4.85,
  "武威",2024,11.24,4.10,3.35,5.04,
  "武威",2025,NA,4.36,3.68,5.26,
  
  "陇南",2017,4.12,1.31,1.52,1.25,
  "陇南",2018,4.17,1.33,0.92,1.34,
  "陇南",2019,4.83,1.64,1.10,1.80,
  "陇南",2020,5.67,1.84,1.26,2.26,
  "陇南",2021,5.96,2.02,1.42,2.49,
  "陇南",2022,5.94,2.07,1.48,2.55,
  "陇南",2023,6.95,2.52,1.83,2.98,
  "陇南",2024,7.76,2.97,2.01,3.28,
  "陇南",2025,NA,3.21,2.23,3.42,
  
  "平凉",2017,5.51,2.17,1.60,2.00,
  "平凉",2018,5.71,2.36,1.73,2.12,
  "平凉",2019,6.53,2.56,1.89,2.67,
  "平凉",2020,7.75,3.03,2.33,3.26,
  "平凉",2021,8.69,3.32,2.61,3.70,
  "平凉",2022,9.35,3.46,2.81,4.08,
  "平凉",2023,10.12,3.87,3.09,4.43,
  "平凉",2024,10.88,4.27,3.49,4.70,
  "平凉",2025,NA,4.51,3.73,4.73,
  
  "白银",2017,5.34,1.93,1.54,2.25,
  "白银",2018,5.43,2.08,1.67,2.22,
  "白银",2019,6.44,2.19,1.75,2.91,
  "白银",2020,7.67,2.63,2.09,3.44,
  "白银",2021,8.02,2.81,2.32,3.56,
  "白银",2022,8.10,2.85,2.39,3.67,
  "白银",2023,8.30,3.02,2.60,4.75,
  "白银",2024,8.79,3.42,2.83,4.79,
  "白银",2025,NA,3.70,3.06,5.03
)

# ====================== 2.数据集构建 ======================
treat_timing <- tribble(
  ~city,~interv_year,
  "兰州",2022,
  "定西",2023,
  "酒泉",2023
)

# 地市面板（不含甘肃）
df_panel <- df_raw %>%
  filter(city != "甘肃") %>%
  left_join(treat_timing, by = "city") %>%
  mutate(interv_year = replace_na(interv_year, 9999L)) %>%
  pivot_longer(cols = c(卫技,执业医师,注册护士), names_to = "staff", values_to = "value") %>%
  filter(!(staff=="卫技" & year==2025)) %>%
  filter(year >= 2017) %>%
  mutate(
    post = ifelse(year >= interv_year, 1L, 0L),
    treat_unit = ifelse(city %in% treat_timing$city, 1L, 0L),
    city = factor(city)
  ) %>%
  drop_na(value)

# 甘肃单独数据集
df_gansu <- df_raw %>% filter(city=="甘肃") %>%
  pivot_longer(cols = c(卫技,执业医师,注册护士), names_to="staff",values_to="value") %>%
  filter(!(staff=="卫技" & year==2025)) %>%
  drop_na(value)


# ============================================================
# Figure 3: CITS fitted curves
# One target-region fitted curve + one comparison-group
# fitted curve in each panel
# ============================================================

library(tidyverse)
library(fixest)
library(ggplot2)

# ====================== 1. Basic settings ======================
# ============================================================
# Figure 3: CITS fitted curves
# One target-region fitted curve + one comparison-group
# fitted curve in each panel
# ============================================================

library(tidyverse)
library(fixest)
library(ggplot2)


# ====================== 1. Basic settings ======================

intervention_years <- c(
  "Lanzhou" = 2022,
  "Dingxi"  = 2023,
  "Jiuquan" = 2023
)

comparison_cities <- c(
  "Tianshui", "Wuwei", "Longnan", "Pingliang", "Baiyin"
)

focal_cities <- c("Lanzhou", "Dingxi", "Jiuquan")

city_names <- c(
  "兰州" = "Lanzhou",
  "定西" = "Dingxi",
  "酒泉" = "Jiuquan",
  "天水" = "Tianshui",
  "武威" = "Wuwei",
  "陇南" = "Longnan",
  "平凉" = "Pingliang",
  "白银" = "Baiyin"
)

col_all <- c(
  "Lanzhou"   = "#D62728",
  "Dingxi"    = "#1F77B4",
  "Jiuquan"   = "#2CA02C",
  "Tianshui"  = "#9467BD",
  "Wuwei"     = "#FF7F0E",
  "Longnan"   = "#8C564B",
  "Pingliang" = "#E377C2",
  "Baiyin"    = "#7F7F7F"
)

shape_all <- c(
  "Lanzhou" = 16,
  "Dingxi" = 17,
  "Jiuquan" = 15,
  "Tianshui" = 18,
  "Wuwei" = 3,
  "Longnan" = 7,
  "Pingliang" = 8,
  "Baiyin" = 4
)

legend_order <- names(col_all)


# ====================== 2. Prepare data ======================

df_plot <- df_panel %>%
  mutate(
    city = recode(
      as.character(city),
      !!!city_names,
      .default = as.character(city)
    ),
    year = as.numeric(year),
    staff = as.character(staff)
  ) %>%
  filter(
    year >= 2017,
    city %in% c(focal_cities, comparison_cities)
  ) %>%
  mutate(
    city = factor(city, levels = legend_order)
  )

# Preserve the original order of staff categories
staff_levels <- unique(df_plot$staff)

# ====================== 3. Fit one CITS model ======================

fit_cits_one <- function(dat_sub, focal_city) {
  
  int_year <- intervention_years[[focal_city]]
  
  dat_model <- dat_sub %>%
    mutate(city = as.character(city)) %>%
    filter(
      city %in% c(focal_city, comparison_cities)
    ) %>%
    drop_na(value) %>%
    mutate(
      focal_city = focal_city,
      intervention_year = int_year,
      treat = ifelse(city == focal_city, 1, 0),
      time = year - int_year,
      post = ifelse(year >= int_year, 1, 0),
      after_time = ifelse(post == 1, time, 0)
    )
  
  model <- feols(
    value ~ time + post + after_time +
      treat:time +
      treat:post +
      treat:after_time | city,
    data = dat_model
  )
  
  dat_model <- dat_model %>%
    mutate(
      fitted = as.numeric(
        predict(model, newdata = dat_model)
      )
    )
  
  # Target-region fitted curve
  target_fitted <- dat_model %>%
    filter(city == focal_city) %>%
    transmute(
      focal_city,
      year,
      fitted,
      fit_group = "Target region"
    )
  
  # Comparison-group fitted curve
  comparison_fitted <- dat_model %>%
    filter(city %in% comparison_cities) %>%
    group_by(focal_city, year) %>%
    summarise(
      fitted = mean(fitted, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      fit_group = "Comparison group"
    )
  
  list(
    observed = dat_model,
    fitted = bind_rows(
      target_fitted,
      comparison_fitted
    ),
    model = model
  )
}


# ====================== 4. Fit all cities and staff indicators ======================

all_results <- list()

for (staff_type in staff_levels) {
  
  dat_staff <- df_plot %>%
    filter(staff == staff_type)
  
  cits_results <- map(
    focal_cities,
    ~ fit_cits_one(dat_staff, .x)
  )
  
  # Observed data
  dat_observed_staff <- map_dfr(
    cits_results,
    "observed"
  ) %>%
    mutate(staff = staff_type)
  
  # Fitted curves
  dat_fitted_staff <- map_dfr(
    cits_results,
    "fitted"
  ) %>%
    mutate(staff = staff_type)
  
  # Target-region labels
  dat_label_staff <- dat_observed_staff %>%
    filter(city == focal_city)
  
  # Intervention-year lines
  intervention_lines_staff <- tibble(
    focal_city = focal_cities,
    intervention_year = as.numeric(
      intervention_years[focal_cities]
    ),
    staff = staff_type
  )
  
  all_results[[staff_type]] <- list(
    observed = dat_observed_staff,
    fitted = dat_fitted_staff,
    label = dat_label_staff,
    intervention = intervention_lines_staff
  )
}


# ====================== 5. Combine all results ======================

dat_observed <- map_dfr(all_results, "observed")

dat_fitted <- map_dfr(all_results, "fitted")

dat_label <- map_dfr(all_results, "label")

intervention_lines <- map_dfr(
  all_results,
  "intervention"
)


# ====================== 6. Set factor levels ======================

dat_observed <- dat_observed %>%
  mutate(
    focal_city = factor(focal_city, levels = focal_cities),
    staff = factor(staff, levels = staff_levels)
  )

dat_fitted <- dat_fitted %>%
  mutate(
    focal_city = factor(focal_city, levels = focal_cities),
    staff = factor(staff, levels = staff_levels)
  )

dat_label <- dat_label %>%
  mutate(
    focal_city = factor(focal_city, levels = focal_cities),
    staff = factor(staff, levels = staff_levels)
  )

intervention_lines <- intervention_lines %>%
  mutate(
    focal_city = factor(focal_city, levels = focal_cities),
    staff = factor(staff, levels = staff_levels)
  )


# ====================== 7. Plot nine-panel figure ======================

p <- ggplot() +
  
  # Observed values: comparison regions
  geom_line(
    data = dat_observed %>%
      filter(city != focal_city),
    aes(
      x = year,
      y = value,
      color = city,
      group = interaction(focal_city, city)
    ),
    linewidth = 0.55,
    alpha = 0.75
  ) +
  
  # Observed values: target region
  geom_line(
    data = dat_observed %>%
      filter(city == focal_city),
    aes(
      x = year,
      y = value,
      color = city,
      group = focal_city
    ),
    linewidth = 1.0,
    alpha = 1
  ) +
  
  # Observed points: comparison regions
  geom_point(
    data = dat_observed %>%
      filter(city != focal_city),
    aes(
      x = year,
      y = value,
      color = city,
      shape = city
    ),
    size = 1.5
  ) +
  
  # Observed points: target region
  geom_point(
    data = dat_observed %>%
      filter(city == focal_city),
    aes(
      x = year,
      y = value,
      color = city,
      shape = city
    ),
    size = 2.0
  ) +
  
  # Target-region fitted curve
  geom_line(
    data = dat_fitted %>%
      filter(fit_group == "Target region"),
    aes(
      x = year,
      y = fitted,
      group = focal_city
    ),
    color = "#D62728",
    linetype = "dashed",
    linewidth = 1.0
  ) +
  
  # Comparison-group fitted curve
  geom_line(
    data = dat_fitted %>%
      filter(fit_group == "Comparison group"),
    aes(
      x = year,
      y = fitted,
      group = focal_city
    ),
    color = "#000000",
    linetype = "dotdash",
    linewidth = 1.0
  ) +
  
  # Labels for target-region observed values
  geom_text(
    data = dat_label,
    aes(
      x = year,
      y = value,
      label = round(value, 1)
    ),
    position = position_nudge(y = 0.1),
    vjust = 0,
    size = 2.8,
    color = "black",
    fontface = "bold",
    family = "Arial",
    show.legend = FALSE,
    check_overlap = TRUE
  ) +
  
  # Intervention-year lines
  geom_vline(
    data = intervention_lines,
    aes(xintercept = intervention_year),
    color = "grey40",
    linetype = "dashed",
    linewidth = 0.7
  ) +
  
  scale_color_manual(
    values = col_all,
    breaks = legend_order,
    drop = FALSE
  ) +
  
  scale_shape_manual(
    values = shape_all,
    breaks = legend_order,
    drop = FALSE
  ) +
  
  # Three rows × three columns
  facet_grid2(
    rows = vars(focal_city),
    cols = vars(staff),
    scales = "free_y",
    independent = "y",
    axes = "all",
    remove_labels = "none",
    labeller = labeller(
      focal_city = c(
        "Lanzhou" = "Lanzhou",
        "Dingxi" = "Dingxi",
        "Jiuquan" = "Jiuquan"
      ),
      staff = c(
        "卫技" = "Total Health Professionals",
        "执业医师" = "Physicians",
        "注册护士" = "Registered Nurses"
      )
    )
  )+
  
  labs(
    x = "Year",
    y = "Per 1000 population",
    color = "Region",
    shape = "Region"
  ) +
  
  theme_bw(base_family = "Arial") +
  theme(
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 9, color = "black"),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 10),
    legend.key.size = unit(0.8, "cm"),
    legend.position = "bottom",
    strip.text = element_text(size = 11, face = "bold"),
    panel.grid = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.line.x = element_line(linewidth = 0.8),
    axis.line.y = element_line(linewidth = 0.8),
    axis.line.x.top = element_blank(),
    axis.line.y.right = element_blank(),
    panel.spacing = unit(0.8, "lines"),
    plot.margin = margin(10, 12, 10, 12)
  )

p
# ====================== 8. Save figures ======================

ggsave(
  "CITS_nine_panel.png",
  plot = p,
  dpi = 600,
  width = 15,
  height = 11,
  units = "in",
  device = "png",
  bg = "white"
)

ggsave(
  "CITS_nine_panel.pdf",
  plot = p,
  width = 15,
  height = 11,
  units = "in",
  device = cairo_pdf
)

#p


# # ====================== 5. Generate three figures ======================
# 
# staff_names <- c(
#   "卫技" = "health_professionals",
#   "执业医师" = "physicians",
#   "注册护士" = "registered_nurses"
# )
# 
# walk(
#   names(staff_names),
#   function(s) {
#     
#     dat_sub <- df_plot %>%
#       filter(staff == s)

# Exclude 2025 for health professionals if unavailable
if (s == "卫技") {
  dat_sub <- dat_sub %>%
    filter(year <= 2024)
}

plot_cits_figure(
  dat_sub = dat_sub,
  outname_base = paste0(
    "Figure3_CITS_",
    staff_names[[s]]
  ),
  y_label = "Per 1000 population",
  label_nudge_y = 0.1
)
}
)
############################甘肃省画图################################

library(tidyverse)
library(fixest)
library(ggplot2)

#===================== 1. 设置干预年份 =====================
policy_yr_gansu <- 2022
type_list <- c("卫技", "执业医师", "注册护士")
staff_labels <- c(
  "卫技" = "Health professionals",
  "执业医师" = "Physicians",
  "注册护士" = "Registered nurses"
)
#===================== 2. 逐类拟合ITS模型并提取拟合值 =====================
its_plot_data <- tibble()

for (ty in type_list) {
  
  dt_mod <- df_gansu %>%
    filter(staff == ty) %>%
    arrange(year) %>%
    drop_na(value) %>%
    mutate(
      time = year - policy_yr_gansu,
      post = ifelse(year >= policy_yr_gansu, 1, 0),
      time_post = time * post
    )
  
  mod <- feols(
    value ~ time + post + time_post,
    data = dt_mod,
    vcov = "hetero"
  )
  
  # 提取模型拟合值
  dt_mod <- dt_mod %>%
    mutate(
      fitted = as.numeric(predict(mod, newdata = dt_mod)),
      # 反事实预测：假设干预后仍维持干预前趋势
      fit_counterfactual = ifelse(
        year >= policy_yr_gansu,
        as.numeric(coef(mod)["(Intercept)"] +
                     coef(mod)["time"] * time),
        NA_real_),
      staff = ty
    )
  
  its_plot_data <- bind_rows(its_plot_data, dt_mod)
}

#===================== 3. 整理绘图数据 =====================
its_plot_data <- its_plot_data %>%
  mutate(
    staff = factor(staff, levels = type_list)
  )

#===================== 4. 绘制ITS图 =====================
p_its_gansu <- ggplot() +
  
  # 实际观测值折线
  geom_line(
    data = its_plot_data,
    aes(x = year, y = value, group = staff),
    color = "#3B6C8E",
    linewidth = 1.1
  ) +
  
  # 实际观测值
  geom_point(
    data = its_plot_data,
    aes(x = year, y = value),
    color = "#3B6C8E",
    size = 2.5
  ) +
  
  # ITS模型拟合曲线
  geom_line(
    data = its_plot_data,
    aes(x = year, y = fitted, group = staff),
    color = "#C44E52",
    linewidth = 1.1,
    linetype = "dashed"
  ) +
  
  # 无干预反事实趋势
  geom_line(
    data = its_plot_data,
    aes(x = year, y = fit_counterfactual, group = staff),
    color = "black",
    linewidth = 1.0,
    linetype = "dotdash",
    na.rm = TRUE
  ) +
  # 2022年干预时间点
  geom_vline(
    xintercept = policy_yr_gansu,
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.7
  ) +
  # 中文类别与拼音对应
  # 修改分面标签
  facet_wrap(
    ~staff,
    nrow = 1,
    scales = "free_y",
    labeller = as_labeller(staff_labels)
  ) +
  
  # 横纵坐标
  scale_x_continuous(
    breaks = sort(unique(its_plot_data$year)),
    expand = expansion(mult = c(0.03, 0.05))
  ) +
  
  labs(
    x = "Year",
    y = "Rate per 1000 population",
    title = NULL
  ) +
  
  # 统一主题风格
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_rect(
      fill = "grey92",
      color = NA
    ),
    strip.text = element_text(
      size = 11,
      face = "bold",
      color = "black"
    ),
    axis.title = element_text(
      size = 11,
      face = "bold"
    ),
    axis.text = element_text(
      size = 10,
      color = "black"
    ),
    axis.line = element_line(
      linewidth = 0.6,
      color = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.5,
      color = "black"
    ),
    panel.spacing = unit(1.2, "lines"),
    plot.margin = margin(8, 10, 8, 8)
  )

# 显示图形
print(p_its_gansu)

#===================== 5. 导出图片 =====================
ggsave(
  "ITS_Gansu.png",
  plot = p_its_gansu,
  width = 12,
  height = 4.5,
  dpi = 600
)

ggsave(
  "ITS_Gansu.pdf",
  plot = p_its_gansu,
  width = 12,
  height = 4.5
)
###########################################Fig3 C##########################
#=====================1.录入原始数据=====================
df_raw <- tribble(
  ~year,~定西,~兰州,~酒泉,~天水,~武威,~陇南,~平凉,~白银,
  2017,2659,30669,3518,7277,5779,2415,3832,4485,
  2018,3287,31407,3651,8128,6602,1906,4054,4542,
  2019,3871,33282,4065,9466,7510,2485,4376,5261,
  2020,4242,34890,4404,10028,7870,2679,4520,5277,
  2021,4986,38215,5088,11377,9685,3817,5224,5722,
  2022,5212,39216,5388,11401,9768,3899,5517,5743,
  2023,5521,41829,5501,11602,10189,4780,6201,5783,
  2024,5946,45923,5998,13059,10841,5165,6811,5977
)

df_doc_raw <- tribble(
  ~year,~定西,~兰州,~酒泉,~天水,~武威,~陇南,~平凉,~白银,
  2017,814,11305,1188,2158,1843,670,1234,1411,
  2018,999,11307,1198,2260,2017,575,1344,1521,
  2019,1125,11437,1180,2496,2052,606,1337,1478,
  2020,1211,11956,1250,2734,2394,727,1454,1507,
  2021,1461,12976,1434,3152,2854,1143,1697,1757,
  2022,1543,12880,1522,3175,2875,961,1762,1774,
  2023,1721,14202,1571,3416,3037,1128,1907,1818,
  2024,1935,16110,1920,3978,3330,1254,2233,1948
)

df_nurse_raw <- tribble(
  ~year,~定西,~兰州,~酒泉,~天水,~武威,~陇南,~平凉,~白银,
  2017,1202,14217,1535,3648,2903,1163,1695,2099,
  2018,1561,14870,1673,4096,3237,918,1778,2038,
  2019,1870,16448,1954,4851,3861,1226,2035,2568,
  2020,2117,17425,2231,4977,3963,1391,2094,2528,
  2021,2209,19240,2545,5476,4741,1825,2340,2622,
  2022,2422,19508,2641,5439,4846,1905,2432,2699,
  2023,2532,20719,2673,5509,4858,2402,2773,2728,
  2024,2663,22266,2814,6112,5083,2439,3073,2810
)

# 转为长格式
pivot_longer_city <- function(dat, varname){
  dat %>% pivot_longer(-year, names_to = "city", values_to = varname)
}

df_total <- pivot_longer_city(df_raw,"value") %>% mutate(type="总医疗人员")
df_doc <- pivot_longer_city(df_doc_raw,"value") %>% mutate(type="执业医师")
df_nurse <- pivot_longer_city(df_nurse_raw,"value") %>% mutate(type="护理人员")
df_long <- bind_rows(df_total,df_doc,df_nurse)

# 分组标记
treat_city <- c("兰州","定西","酒泉")
ctrl_city <- c("天水","武威","陇南","平凉","白银")
df_long <- df_long %>%
  mutate(group = ifelse(city %in% treat_city,"Treat","Control"))


library(tidyverse)
library(fixest)
library(ggplot2)

#=============================
# 1. 设置处理组、比较组和干预年份
#=============================

target_cities <- c("兰州", "定西", "酒泉")
pure_ctrl_cities <- c("天水", "武威", "陇南", "平凉", "白银")

treat_timing <- tibble(
  city = c("兰州", "定西", "酒泉"),
  policy_yr = c(2022, 2023, 2023)
)

type_list <- c("总医疗人员", "执业医师", "护理人员")

# 中文名称转换为英文
city_labels <- c(
  "兰州" = "Lanzhou",
  "定西" = "Dingxi",
  "酒泉" = "Jiuquan",
  "天水" = "Tianshui",
  "武威" = "Wuwei",
  "陇南" = "Longnan",
  "平凉" = "Pingliang",
  "白银" = "Baiyin"
)

type_labels <- c(
  "总医疗人员" = "Total health professionals",
  "执业医师" = "Physicians",
  "护理人员" = "Registered nurses"
)

#=============================
# 2. 循环拟合CITS模型并提取拟合值
#=============================

cits_plot_data <- tibble()
cits_fitted_data <- tibble()

for (tc in target_cities) {
  
  for (ty in type_list) {
    
    policy_yr <- treat_timing$policy_yr[
      treat_timing$city == tc
    ]
    
    # 提取目标地区和五个比较地区
    dt_mod <- df_long %>%
      filter(
        type == ty,
        city %in% c(tc, pure_ctrl_cities)
      ) %>%
      drop_na(value) %>%
      mutate(
        time = year - policy_yr,
        post = ifelse(year >= policy_yr, 1, 0),
        treat = ifelse(city == tc, 1, 0),
        treat_time = treat * time,
        treat_post = treat * post,
        treat_time_post = treat * time * post
      )
    
    # CITS模型
    mod <- feols(
      value ~ time + post + time:post +
        treat_time + treat_post + treat_time_post | city,
      data = dt_mod,
      vcov = "hetero"
    )
    
    # 模型预测值
    dt_mod <- dt_mod %>%
      mutate(
        fitted = as.numeric(
          predict(mod, newdata = dt_mod)
        ),
        treat_city = tc,
        type = ty
      )
    
    # 保存实际观测值
    cits_plot_data <- bind_rows(
      cits_plot_data,
      dt_mod
    )
    
    # 目标地区拟合曲线
    target_fit <- dt_mod %>%
      filter(city == tc) %>%
      transmute(
        treat_city = tc,
        type = ty,
        year,
        fitted,
        fit_group = "Target region"
      )
    
    # 五个比较地区拟合值按年份取算术平均
    control_fit <- dt_mod %>%
      filter(city %in% pure_ctrl_cities) %>%
      group_by(year) %>%
      summarise(
        fitted = mean(fitted, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(
        treat_city = tc,
        type = ty,
        fit_group = "Comparison group"
      )
    
    cits_fitted_data <- bind_rows(
      cits_fitted_data,
      target_fit,
      control_fit
    )
  }
}

#=============================
# 3. 数据整理及英文名称转换
#=============================

cits_plot_data <- cits_plot_data %>%
  mutate(
    city_en = recode(
      as.character(city),
      !!!city_labels
    ),
    treat_city_en = recode(
      as.character(treat_city),
      !!!city_labels
    ),
    type_en = factor(
      recode(as.character(type), !!!type_labels),
      levels = unname(type_labels)
    ),
    city_en = factor(
      city_en,
      levels = unname(city_labels)
    )
  )

cits_fitted_data <- cits_fitted_data %>%
  mutate(
    treat_city_en = recode(
      as.character(treat_city),
      !!!city_labels
    ),
    type_en = factor(
      recode(as.character(type), !!!type_labels),
      levels = unname(type_labels)
    )
  )

#=============================
# 4. 绘制CITS图
#=============================
library(ggh4x)
p_cits <- ggplot() +
  
  # 比较地区实际观测折线
  geom_line(
    data = cits_plot_data %>%
      filter(city != treat_city),
    aes(
      x = year,
      y = value,
      color = city_en,
      group = interaction(treat_city_en, city_en)
    ),
    linewidth = 0.55,
    alpha = 0.75
  ) +
  
  # 目标地区实际观测折线（加粗）
  geom_line(
    data = cits_plot_data %>%
      filter(city == treat_city),
    aes(
      x = year,
      y = value,
      color = city_en,
      group = treat_city_en
    ),
    linewidth = 1.3,
    alpha = 1
  ) +
  
  # 比较地区实际观测点
  geom_point(
    data = cits_plot_data %>%
      filter(city != treat_city),
    aes(
      x = year,
      y = value,
      color = city_en
    ),
    size = 1.5,
    alpha = 0.75
  ) +
  
  # 目标地区实际观测点
  geom_point(
    data = cits_plot_data %>%
      filter(city == treat_city),
    aes(
      x = year,
      y = value,
      color = city_en
    ),
    size = 2.8
  ) +
  
  # 目标地区CITS拟合曲线
  geom_line(
    data = cits_fitted_data %>%
      filter(fit_group == "Target region"),
    aes(
      x = year,
      y = fitted,
      group = interaction(treat_city_en, type_en)
    ),
    color = "#C44E52",
    linewidth = 1.1,
    linetype = "dashed"
  ) +
  
  # 五个比较地区平均拟合曲线
  geom_line(
    data = cits_fitted_data %>%
      filter(fit_group == "Comparison group"),
    aes(
      x = year,
      y = fitted,
      group = interaction(treat_city_en, type_en)
    ),
    color = "black",
    linewidth = 1.0,
    linetype = "dotdash"
  ) +
  
  # 各目标地区对应的干预年份
  geom_vline(
    data = treat_timing %>%
      mutate(
        treat_city_en = recode(city, !!!city_labels)
      ),
    aes(xintercept = policy_yr),
    linetype = "dashed",
    color = "grey45",
    linewidth = 0.7
  ) +
  
  # 三行三列分面
  facet_grid2(
    rows = vars(treat_city_en),
    cols = vars(type_en),
    scales = "free_y",
    independent = "y",
    axes = "all"
  ) +
  
  scale_x_continuous(
    breaks = sort(unique(cits_plot_data$year)),
    expand = expansion(mult = c(0.03, 0.05))
  ) +
  
  labs(
    x = "Year",
    y = "Number of healthcare personnel",
    color = "Region"
  ) +
  
  theme_classic(base_size = 12) +
  
  theme(
    strip.background = element_rect(
      fill = "grey92",
      color = NA
    ),
    strip.text = element_text(
      size = 10.5,
      face = "bold",
      color = "black"
    ),
    axis.title = element_text(
      size = 11,
      face = "bold"
    ),
    axis.text = element_text(
      size = 9.5,
      color = "black"
    ),
    axis.line = element_line(
      linewidth = 0.6,
      color = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.5,
      color = "black"
    ),
    legend.position = "bottom",
    legend.title = element_text(
      size = 10,
      face = "bold"
    ),
    legend.text = element_text(size = 9),
    panel.spacing = unit(1.1, "lines"),
    plot.margin = margin(8, 10, 8, 8)
  )

# 显示图形
print(p_cits)

#=============================
# 5. 导出图片
#=============================

ggsave(
  "CITS_three_cities_three_types.png",
  plot = p_cits,
  width = 12,
  height = 8,
  dpi = 600
)

ggsave(
  "CITS_three_cities_three_types.pdf",
  plot = p_cits,
  width = 12,
  height = 8
)
##############################Fig3 B##########################
library(tidyverse)
library(fixest)
library(ggbreak)

# ========== 1.甘肃原始绝对人数 ==========
gansu_abs <- tribble(
  ~year, ~卫技, ~执业医师, ~注册护士,
  2017, 72810, 25023, 33659,
  2018, 77060, 25881, 36124,
  2019, 85343, 26137, 42293,
  2020, 90287, 28070, 44856,
  2021, 103005,32024, 50212,
  2022, 106951,32612, 51908,
  2023, 113739,35551, 54971,
  2024, 124596,40399, 59107
) %>%
  pivot_longer(cols = c(卫技,执业医师,注册护士), names_to="staff", values_to="value")

type_list <- c("卫技","执业医师","注册护士")
policy_yr <- 2022
# ========== 2.逐指标ITS拟合，收集拟合值+反事实+系数 ==========
its_fit <- tibble()
its_res <- tibble()

for(ty in type_list){
  dt <- gansu_abs %>% filter(staff==ty) %>% arrange(year) %>%
    mutate(time = year- policy_yr,
           post = ifelse(year>=policy_yr,1L,0L),
           time_post = time*post)
  mod <- feols(value ~ time + post + time_post, data=dt, vcov="hetero")
  
  dt <- dt %>% mutate(
    fit_obs = predict(mod),
    fit_counterfactual = coef(mod)["(Intercept)"] + coef(mod)["time"]*time
  )
  its_fit <- bind_rows(its_fit, dt)
  
  resid_vec <- residuals(mod)
  dw <- sum(diff(resid_vec)^2)/sum(resid_vec^2)
  coef_tb <- coeftable(mod) %>% as_tibble(rownames="term")
  ci_tb <- confint(mod) %>% as_tibble(rownames="term") %>%
    rename(ci_low=`2.5 %`, ci_high=`97.5 %`)
  its_res <- bind_rows(its_res,
                       left_join(coef_tb,ci_tb,by="term") %>% mutate(staff=ty, dw=round(dw,3)))
}

# ========== 3. 英文指标名称 ==========
staff_labels <- c(
  "卫技" = "Health professionals",
  "执业医师" = "Physicians",
  "注册护士" = "Registered nurses"
)

its_fit <- its_fit %>%
  mutate(
    staff_en = factor(
      recode(staff, !!!staff_labels),
      levels = unname(staff_labels)
    )
  )

# ========== 4. 绘制ITS图 ==========
p_its_abs <- ggplot(its_fit, aes(x = year)) +
  
  # 实际观测值
  geom_line(
    aes(y = value),
    color = "#3B6C8E",
    linewidth = 1.1
  ) +
  geom_point(
    aes(y = value),
    color = "#3B6C8E",
    size = 2.5
  ) +
  
  # ITS模型拟合值
  geom_line(
    aes(y = fit_obs),
    color = "#C44E52",
    linewidth = 1.1,
    linetype = "dashed"
  ) +
  
  # 无干预反事实趋势
  geom_line(
    aes(y = fit_counterfactual),
    color = "black",
    linewidth = 1.0,
    linetype = "dotdash"
  ) +
  
  # 2022年干预时间点
  geom_vline(
    xintercept = policy_yr,
    color = "grey45",
    linetype = "dashed",
    linewidth = 0.7
  ) +
  
  # 三个横向面板，各自独立Y轴
  facet_wrap(
    ~staff_en,
    nrow = 1,
    scales = "free_y"
  ) +
  
  scale_x_continuous(
    breaks = 2017:2024,
    expand = expansion(mult = c(0.03, 0.05))
  ) +
  
  labs(
    x = "Year",
    y = "Number of healthcare personnel"
  ) +
  
  theme_classic(base_size = 12) +
  
  theme(
    strip.background = element_rect(
      fill = "grey92",
      color = NA
    ),
    strip.text = element_text(
      size = 11,
      face = "bold",
      color = "black"
    ),
    axis.title = element_text(
      size = 11,
      face = "bold"
    ),
    axis.text = element_text(
      size = 10,
      color = "black"
    ),
    axis.line = element_line(
      linewidth = 0.6,
      color = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.5,
      color = "black"
    ),
    panel.spacing = unit(1.2, "lines"),
    plot.margin = margin(8, 10, 8, 8)
  )

print(p_its_abs)

# ========== 5. 导出图片 ==========
ggsave(
  "ITS_Gansu_absolute_numbers.png",
  plot = p_its_abs,
  width = 12,
  height = 4,
  dpi = 600
)

ggsave(
  "ITS_Gansu_absolute_numbers.pdf",
  plot = p_its_abs,
  width = 12,
  height = 4
)


###############################Fig4 A######################

library(tidyverse)
library(fixest)

raw_df <- tribble(
  ~year, ~定西, ~兰州, ~天水, ~白银, ~武威, ~平凉, ~陇南,
  2018, 1548, 3446, 1614, 1033, 1454, 1529, 1052,
  2019, 1659, 3283, 1616, 1082, 1453, 1576, 1360,
  2020, 1809, 3418, 1873, 1148, 1512, 1567, 1455,
  2021, 1954, 3541, 1952, 1255, 1466, 1816, 1623,
  2022, 2061, 3499, 2103, 1249, 1452, 1946, 1628,
  2023, 2358, 3987, 2420, 1283, 1532, 2145, 1848,
  2024, 2804, 5052, 2992, 1556, 1769, 2465, 2325
)

panel_df <- raw_df %>%
  pivot_longer(cols = c(定西,兰州,天水,白银,武威,平凉,陇南),
               names_to = "city", values_to = "y") %>%
  arrange(city, year)

ctrl_cities <- c("天水","白银","武威","平凉","陇南")

######################修改模型############################
dt_lz <- panel_df %>%
  filter(city %in% c("兰州", ctrl_cities)) %>%
  mutate(
    policy_yr = 2023L,
    time = year - policy_yr,
    post = ifelse(year >= policy_yr, 1L, 0L),
    time_post = time * post,
    treat = ifelse(city == "兰州", 1L, 0L),
    treat_time = treat * time,
    treat_post = treat * post,
    treat_time_post = treat * time_post
  )

mod_lz_extended <- feols(
  y ~ time + post + time_post +
    treat_time + treat_post + treat_time_post | city,
  data = dt_lz,
  vcov = "hetero"
)

summary(mod_lz_extended)
###############定西####################
dt_dx <- panel_df %>%
  filter(city %in% c("定西", ctrl_cities)) %>%
  mutate(
    policy_yr = 2023L,
    time = year - policy_yr,
    post = ifelse(year >= policy_yr, 1L, 0L),
    time_post = time * post,
    treat = ifelse(city == "定西", 1L, 0L),
    treat_time = treat * time,
    treat_post = treat * post,
    treat_time_post = treat * time_post
  )

mod_dx_extended <- feols(
  y ~ time + post + time_post +
    treat_time + treat_post + treat_time_post | city,
  data = dt_dx,
  vcov = "hetero"
)

summary(mod_dx_extended)

###################合并模型#########################
library(tidyverse)
library(fixest)

# ==============================
# 1. 合并模型对象
# ==============================

model_list <- list(
  "兰州" = mod_lz_extended,
  "定西" = mod_dx_extended
)

policy_years <- c(
  "兰州" = 2023L,
  "定西" = 2023L
)

cits_results <- tibble()

# ==============================
# 2. 循环提取回归系数和95%CI
# ==============================

for (tc in names(model_list)) {
  
  mod <- model_list[[tc]]
  
  coef_tb <- coeftable(mod) %>%
    as_tibble(rownames = "term")
  
  ci_tb <- confint(mod, vcov = vcov(mod)) %>%
    as_tibble(rownames = "term") %>%
    rename(
      ci_low = `2.5 %`,
      ci_high = `97.5 %`
    )
  
  temp <- left_join(coef_tb, ci_tb, by = "term") %>%
    mutate(
      treat_city = tc,
      policy_year = policy_years[[tc]]
    )
  
  cits_results <- bind_rows(cits_results, temp)
}

#=============================
# 1. 设置城市名称
#=============================

city_labels <- c(
  "兰州" = "Lanzhou",
  "定西" = "Dingxi",
  "天水" = "Tianshui",
  "白银" = "Baiyin",
  "武威" = "Wuwei",
  "平凉" = "Pingliang",
  "陇南" = "Longnan"
)

target_cities <- c("兰州", "定西")

#=============================
# 2. 提取模型拟合值
#=============================

plot_observed <- tibble()
plot_fitted <- tibble()

for (tc in target_cities) {
  
  # 选择对应模型和数据
  if (tc == "兰州") {
    mod <- mod_lz_extended
    dt <- dt_lz
  } else {
    mod <- mod_dx_extended
    dt <- dt_dx
  }
  
  # 计算模型预测值
  dt <- dt %>%
    mutate(
      fitted = as.numeric(
        predict(mod, newdata = dt)
      ),
      treat_city = tc
    )
  
  plot_observed <- bind_rows(
    plot_observed,
    dt
  )
  
  # 目标城市拟合曲线
  target_fit <- dt %>%
    filter(city == tc) %>%
    transmute(
      treat_city = tc,
      year,
      fitted,
      fit_group = "Target region"
    )
  
  # 五个比较城市拟合值的年度平均
  control_fit <- dt %>%
    filter(city %in% ctrl_cities) %>%
    group_by(year) %>%
    summarise(
      fitted = mean(fitted, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      treat_city = tc,
      fit_group = "Comparison group"
    )
  
  plot_fitted <- bind_rows(
    plot_fitted,
    target_fit,
    control_fit
  )
}

#=============================
# 3. 转换英文名称
#=============================

plot_observed <- plot_observed %>%
  mutate(
    city_en = recode(city, !!!city_labels),
    target_en = recode(treat_city, !!!city_labels),
    target_en = factor(
      target_en,
      levels = c("Lanzhou", "Dingxi")
    )
  )

plot_fitted <- plot_fitted %>%
  mutate(
    target_en = factor(
      recode(treat_city, !!!city_labels),
      levels = c("Lanzhou", "Dingxi")
    )
  )

#=============================
# 4. 绘制CITS图
#=============================

p_cits <- ggplot() +
  
  # 比较城市实际观测折线
  geom_line(
    data = plot_observed %>%
      filter(city != treat_city),
    aes(
      x = year,
      y = y,
      color = city_en,
      group = interaction(target_en, city_en)
    ),
    linewidth = 0.55,
    alpha = 0.75
  ) +
  
  # 目标城市实际观测折线（加粗）
  geom_line(
    data = plot_observed %>%
      filter(city == treat_city),
    aes(
      x = year,
      y = y,
      color = city_en,
      group = target_en
    ),
    linewidth = 1.3
  ) +
  
  # 比较城市实际观测点
  geom_point(
    data = plot_observed %>%
      filter(city != treat_city),
    aes(
      x = year,
      y = y,
      color = city_en
    ),
    size = 1.5,
    alpha = 0.75
  ) +
  
  # 目标城市实际观测点
  geom_point(
    data = plot_observed %>%
      filter(city == treat_city),
    aes(
      x = year,
      y = y,
      color = city_en
    ),
    size = 2.8
  ) +
  
  # 目标城市模型拟合曲线
  geom_line(
    data = plot_fitted %>%
      filter(fit_group == "Target region"),
    aes(
      x = year,
      y = fitted,
      group = target_en
    ),
    color = "#C44E52",
    linewidth = 1.1,
    linetype = "dashed"
  ) +
  
  # 比较组平均拟合曲线
  geom_line(
    data = plot_fitted %>%
      filter(fit_group == "Comparison group"),
    aes(
      x = year,
      y = fitted,
      group = target_en
    ),
    color = "black",
    linewidth = 1.0,
    linetype = "dotdash"
  ) +
  
  # 对应城市干预年份
  geom_vline(
    xintercept = c(2023),
    linetype = "dashed",
    color = "grey45",
    linewidth = 0.7
  ) +
  
  # 两个城市分别一个面板
  facet_wrap(
    ~target_en,
    nrow = 1,
    scales = "free_y"
  ) +
  
  scale_x_continuous(
    breaks = 2018:2024,
    expand = expansion(mult = c(0.03, 0.05))
  ) +
  
  labs(
    x = "Year",
    y = "Number of TCM practitioners",
    color = "Region"
  ) +
  
  theme_classic(base_size = 12) +
  
  theme(
    strip.background = element_rect(
      fill = "grey92",
      color = NA
    ),
    strip.text = element_text(
      size = 11,
      face = "bold",
      color = "black"
    ),
    axis.title = element_text(
      size = 11,
      face = "bold"
    ),
    axis.text = element_text(
      size = 10,
      color = "black"
    ),
    axis.line = element_line(
      linewidth = 0.6,
      color = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.5,
      color = "black"
    ),
    legend.position = "bottom",
    legend.title = element_text(
      size = 10,
      face = "bold"
    ),
    legend.text = element_text(size = 9),
    panel.spacing = unit(1.5, "lines"),
    plot.margin = margin(8, 10, 8, 8)
  )

print(p_cits)

#=============================
# 5. 导出图片
#=============================

ggsave(
  "CITS_Lanzhou_Dingxi.png",
  plot = p_cits,
  width = 10,
  height = 4.5,
  dpi = 600
)

ggsave(
  "CITS_Lanzhou_Dingxi.pdf",
  plot = p_cits,
  width = 10,
  height = 4.5
)
######################Fig6-jiuquan########################### 
library(tidyverse)
library(fixest)
library(broom)

# ===================== 数据录入（6市：酒泉 + 对照组，2017-2024） =====================
# 处理城市：酒泉；对照组：天水、武威、陇南、平凉、白银
# 单位：门诊/手术=人次；住院=人次
raw_op <- tribble(
  ~year,~酒泉,~天水,~武威,~陇南,~平凉,~白银,
  2017,2791839,4517869,2866380,3126869,3613373,2286895,
  2018,2951639,4665178,3289226,3563436,3726601,2472740,
  2019,2916334,5238810,3311140,3728516,3843147,2562867,
  2020,2489076,4622489,3219004,3551826,3287227,2332186,
  2021,2661520,4215821,3416260,3648040,3164616,2886028,
  2022,2417514,3782607,3300490,3622634,3400931,2648537,
  2023,2951993,4850446,3695534,4583268,3654408,3211651,
  2024,3073150,5142498,3976960,4670097,3813454,3239254
  
)
raw_ip <- tribble(
  ~year,~酒泉,~天水,~武威,~陇南,~平凉,~白银,
  2017,162359,285023,214274,227113,282061,175762,
  2018,173848,306032,250140,273870,309301,200372,
  2019,183578,325275,266547,312133,322782,212512,
  2020,165574,268026,243583,267824,264752,167338,
  2021,160279,254975,242307,247169,271283,163643,
  2022,158459,245193,225964,222719,278875,157349,
  2023,204334,351260,295269,303516,368762,226839,
  2024,208060,381988,305507,428288,374550,232598
)
raw_sx <- tribble(
  ~year,~酒泉,~天水,~武威,~陇南,~平凉,~白银,
  2017,28043,52104,35711,32074,38772,23191,
  2018,23783,54609,37788,36341,46730,25771,
  2019,24996,59333,40369,40953,55791,28943,
  2020,31103,51853,44832,40839,57199,28804,
  2021,32001,60596,50317,38620,46010,34453,
  2022,33100,52650,59005,37227,41770,29459,
  2023,39251,62398,49315,48787,78347,36713,
  2024,41304,78134,60060,70732,66290,43368
)

to_long <- function(dat, varname) dat %>% pivot_longer(-year, names_to = "city", values_to = varname)
df <- inner_join(
  inner_join(to_long(raw_op,"outpatient"), to_long(raw_ip,"inpatient"), by=c("year","city")),
  to_long(raw_sx,"surgery"), by=c("year","city")
)

# ===================== 计算CITS(2017定基%)与绝对增量 =====================
df <- df %>%
  arrange(city, year) %>%
  group_by(city) %>%
  mutate(
    base_op = outpatient[year==2017], base_ip = inpatient[year==2017], base_sx = surgery[year==2017],
    outpatient_1k = outpatient / 10000,
    inpatient_1k  = inpatient / 10000,
    surgery_1k    = surgery / 10000,
    cits_op = (outpatient - base_op)/base_op*100,
    cits_ip = (inpatient  - base_ip)/base_ip*100,
    cits_sx = (surgery    - base_sx)/base_sx*100,
    dlt_op  = outpatient - base_op,
    dlt_ip  = inpatient  - base_ip,
    dlt_sx  = surgery    - base_sx
  ) %>% ungroup()


treat_city <- "酒泉"
ctrl_cities <- c("天水","武威","陇南","平凉","白银")
shock_year <- 2023

df_panel <- df %>%
  group_by(city) %>% arrange(year) %>% mutate(time=row_number()) %>% ungroup() %>%
  mutate(
    time = year - shock_year,
    post = ifelse(year >= shock_year, 1, 0),
    treat = ifelse(city == treat_city, 1, 0),
    treat_time = treat * time,
    treat_post = treat*post,
    treat_time_post = treat*time*post
  )

outcomes <- c("outpatient_1k","inpatient_1k","surgery_1k")
ind_label <- c(
  outpatient_1k = "门诊量",
  inpatient_1k  = "住院量",
  surgery_1k    = "手术量"
)

run_itsc <- function(outcome){
  dt <- df_panel %>% filter(city %in% c(treat_city, ctrl_cities))
  mod <- feols(as.formula(paste(outcome, "~ time + post + time:post + treat_time + treat_post + treat_time_post | city")),
               data=dt, vcov= NW(lag = 1) ~ city + year ) #"hetero"
  dw <- sum(diff(residuals(mod))^2)/sum(residuals(mod)^2)
  coef_tb <- coeftable(mod) %>% as_tibble(rownames="term")
  ci_tb <- confint(mod) %>% as_tibble(rownames="term") %>% rename(ci_low=`2.5 %`, ci_high=`97.5 %`)
  left_join(coef_tb, ci_tb, by="term") %>%
    mutate(outcome=outcome, dw=dw, treat_city_name = treat_city)
}

itsc_res <- map_dfr(outcomes, run_itsc)

itsc_out <- itsc_res %>%
  filter(term %in% c("treat_post","treat_time_post")) %>%
  mutate(
    处理城市 = treat_city,
    指标 = if_else(outcome=="outpatient_1k","门诊量", if_else(outcome=="inpatient_1k","住院量","手术量")),
    效应 = if_else(term=="treat_post","水平跳变(level shift)","斜率变化Δ(slope change)"),
    系数 = round(Estimate,3),
    稳健标准误 = round(`Std. Error`,3),
    `95%CI` = paste0("[", round(ci_low,3), ", ", round(ci_high,3), "]"),
    P值 = round(`Pr(>|t|)`,4),
    sig = case_when(`Pr(>|t|)`<0.001~"***", `Pr(>|t|)`<0.01~"**", `Pr(>|t|)`<0.05~"*", `Pr(>|t|)`<0.1~".", TRUE~""),
    DW = round(dw,3)
  ) %>%
  select(处理城市, 指标, 效应, 系数, 稳健标准误, `95%CI`, P值, sig, DW)

library(writexl)
cat("\n===== ITS-C 受控间断时间序列 酒泉 vs 对照组 断点2023 =====\n")
print(itsc_out, n=Inf)
write_xlsx(itsc_out, "ITS-C_酒泉_门诊住院手术_断点2023_加入趋势.xlsx") 


#=============================
# 1. 设置绘图参数
#=============================
#===================== 1. 整理绘图数据 =====================

library(tidyverse)
library(ggplot2)
library(fixest)

treat_city <- "酒泉"
ctrl_cities <- c("天水", "武威", "陇南", "平凉", "白银")
shock_year <- 2023

outcomes <- c("outpatient_1k", "inpatient_1k", "surgery_1k")

# 指标英文名称
ind_label <- c(
  outpatient_1k = "Outpatient visits",
  inpatient_1k  = "Inpatient admissions",
  surgery_1k    = "Surgical procedures"
)

# 城市数据
dt <- df_panel %>%
  filter(city %in% c(treat_city, ctrl_cities)) %>%
  arrange(city, year)

# 实际观测值
plot_observed <- map_dfr(outcomes, function(outcome) {
  dt %>%
    transmute(
      year,
      city,
      outcome = outcome,
      value = .data[[outcome]]
    )
}) %>%
  mutate(
    group = ifelse(city == treat_city, "Jiuquan", "Comparison regions")
  )

# 分别拟合三个指标，提取模型预测值
plot_fitted <- map_dfr(outcomes, function(outcome) {
  
  mod <- feols(
    as.formula(
      paste0(
        outcome,
        " ~ time + post + time:post + treat_time + treat_post + treat_time_post | city"
      )
    ),
    data = dt,
    vcov = NW(lag = 1) ~ city + year
  )
  
  dt_fit <- dt %>%
    mutate(fitted = predict(mod, newdata = dt))
  
  # 酒泉拟合值
  fit_treat <- dt_fit %>%
    filter(city == treat_city) %>%
    transmute(
      year,
      outcome = outcome,
      fitted,
      fit_group = "Jiuquan fitted"
    )
  
  # 五个对照地区拟合值的年度均值
  fit_control <- dt_fit %>%
    filter(city %in% ctrl_cities) %>%
    group_by(year) %>%
    summarise(
      fitted = mean(fitted, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      outcome = outcome,
      fit_group = "Comparison regions fitted"
    )
  
  bind_rows(fit_treat, fit_control)
})

# 指标顺序和标题
plot_observed$outcome <- factor(
  plot_observed$outcome,
  levels = outcomes,
  labels = ind_label[outcomes]
)

plot_fitted$outcome <- factor(
  plot_fitted$outcome,
  levels = outcomes,
  labels = ind_label[outcomes]
)


#===================== 2. 绘图 =====================

p <- ggplot() +
  
  # 对照地区实际观测值
  geom_line(
    data = plot_observed %>% filter(city %in% ctrl_cities),
    aes(x = year, y = value, group = city, color = city),
    linewidth = 0.65,
    alpha = 0.75
  ) +
  
  # 酒泉实际观测值
  geom_line(
    data = plot_observed %>% filter(city == treat_city),
    aes(x = year, y = value, group = city),
    color = "#2166AC",
    linewidth = 1.15
  ) +
  geom_point(
    data = plot_observed %>% filter(city == treat_city),
    aes(x = year, y = value),
    color = "#2166AC",
    size = 1.8
  ) +
  
  # 酒泉模型拟合值
  geom_line(
    data = plot_fitted %>% filter(fit_group == "Jiuquan fitted"),
    aes(x = year, y = fitted),
    color = "#D73027",
    linewidth = 1.05,
    linetype = "dashed"
  ) +
  
  # 对照地区模型拟合值均值
  geom_line(
    data = plot_fitted %>%
      filter(fit_group == "Comparison regions fitted"),
    aes(x = year, y = fitted),
    color = "black",
    linewidth = 1.05,
    linetype = "dotdash"
  ) +
  
  # 2023年干预点
  geom_vline(
    xintercept = shock_year,
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.7
  ) +
  
  facet_wrap(
    ~ outcome,
    nrow = 1,
    scales = "free_y"
  ) +
  
  scale_x_continuous(
    breaks = sort(unique(dt$year))
  ) +
  
  scale_color_manual(
    values = c(
      "天水" = "#4DAF4A",
      "武威" = "#984EA3",
      "陇南" = "#FF7F00",
      "平凉" = "#A65628",
      "白银" = "#F781BF"
    ),
    breaks = c("天水", "武威", "陇南", "平凉", "白银"),
    labels = c(
      "Tianshui",
      "Wuwei",
      "Longnan",
      "Pingliang",
      "Baiyin"
    ),
    name = "Region"
  )+
  
  labs(
    x = "Year",
    y = "Number of patients"
  ) +
  
  theme_bw(base_size = 10) +
  
  theme(
    strip.background = element_rect(
      fill = "grey80",
      color = "black",
      linewidth = 0.6
    ),
    strip.text = element_text(
      face = "bold",
      size = 10,
      color = "black"
    ),
    axis.title = element_text(
      face = "bold",
      size = 10
    ),
    axis.text = element_text(
      size = 10,
      color = "black"
    ),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(
      color = "grey90",
      linewidth = 0.35
    ),
    legend.position = "bottom",
    legend.title = element_text(
      face = "bold",
      size = 8
    ),
    legend.text = element_text(size = 8),
    panel.spacing = unit(1, "lines")
  )

print(p)

# 保存图片
ggsave(
  "Jiuquan_CITS.png",
  plot = p,
  width = 12,
  height = 3.5,
  dpi = 600
)
ggsave(
  "Jiuquan_CITS..pdf",
  plot = p,
  width = 10,
  height = 3.5
)

