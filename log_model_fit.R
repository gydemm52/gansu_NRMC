#===========================Fig S7 log model======================
##=====================1. 转为长面板格式=====================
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
  ungroup() %>%
  mutate(
    log_y = log(y)
  )

#=====================2. 参数设置=====================
policy_years <- c(
  "兰州" = 2022,
  "酒泉" = 2023,
  "定西" = 2023
)

target_cities <- c("兰州", "酒泉", "定西")

pure_ctrl_cities <- c(
  "天水", "武威", "陇南", "平凉", "白银"
)

type_list <- c("总医疗人员", "执业医师", "护理人员")

its_het_res_log <- tibble()

#=====================3. 循环建立对数尺度CITS模型=====================
for(tc in target_cities){
  for(ty in type_list){
    
    # 当前处理城市的干预年份
    policy_year <- policy_years[[tc]]
    
    dt_mod <- df_prep %>%
      filter(
        type == ty,
        city %in% c(tc, pure_ctrl_cities)
      ) %>%
      mutate(
        # 以干预年份为时间中心
        time = year - policy_year,
        
        # 干预变量
        post = ifelse(year >= policy_year, 1, 0),
        
        # 处理组变量
        treat = ifelse(city == tc, 1, 0),
        
        # 交互项
        treat_time = treat * time,
        treat_post = treat * post,
        treat_time_post = treat * time * post
      )
    
    # 对数尺度CITS模型
    mod <- feols(
      log_y ~ time + post + time:post +
        treat_time + treat_post + treat_time_post | city,
      data = dt_mod,
      vcov = "hetero"
    )
    
    # 提取回归系数
    coef_tb <- coeftable(mod) %>%
      as_tibble(rownames = "term")
    
    # 提取95%置信区间
    ci_tb <- confint(mod) %>%
      as_tibble(rownames = "term") %>%
      rename(
        ci_low_log = `2.5 %`,
        ci_high_log = `97.5 %`
      )
    
    # 合并结果
    temp <- left_join(coef_tb, ci_tb, by = "term") %>%
      mutate(
        treat_city = tc,
        policy_year = policy_year,
        type = ty
      )
    
    its_het_res_log <- bind_rows(
      its_het_res_log,
      temp
    )
  }
}

#=====================4. 提取核心交互项并转换为百分比=====================

its_het_out_log <- its_het_res_log %>%
  filter(
    term %in% c(
      "treat_time",
      "treat_post",
      "treat_time_post"
    )
  ) %>%
  mutate(
    
    # 原始对数尺度回归系数
    beta_log = round(Estimate, 4),
    
    # 对数尺度标准误
    se_log = round(`Std. Error`, 4),
    
    # 转换为百分比变化
    percent_change = (exp(Estimate) - 1) * 100,
    
    # 转换95%置信区间为百分比
    percent_ci_low = (exp(ci_low_log) - 1) * 100,
    percent_ci_high = (exp(ci_high_log) - 1) * 100,
    
    # 显著性标记
    sig = case_when(
      `Pr(>|t|)` < 0.001 ~ "***",
      `Pr(>|t|)` < 0.01  ~ "**",
      `Pr(>|t|)` < 0.05  ~ "*",
      TRUE ~ ""
    ),
    
    p_value = round(`Pr(>|t|)`, 4),
    
    # 效应类型
    term_label = case_when(
      term == "treat_time" ~ "Pre-intervention slope difference",
      term == "treat_post" ~ "Level change",
      term == "treat_time_post" ~ "Slope change"
    )
  ) %>%
  mutate(
    percent_change = round(percent_change, 2),
    percent_ci_low = round(percent_ci_low, 2),
    percent_ci_high = round(percent_ci_high, 2),
    
    percent_ci = paste0(
      "[", percent_ci_low, ", ",
      percent_ci_high, "]"
    ),
    
    p_sig = paste0(p_value, sig)
  ) %>%
  select(
    treat_city,
    type,
    term_label,
    beta_log,
    se_log,
    percent_change,
    percent_ci,
    p_sig
  )

# 查看结果
print(its_het_out_log, n = Inf)

#=====================5. 导出Excel=====================
library(openxlsx)

write.xlsx(
  its_het_out_log,
  file = "CITS_log_scale_pureCtrl_result.xlsx",
  overwrite = TRUE
)

#=========================Fig S8 log model fit=========================

library(tidyverse)
library(fixest)
library(openxlsx)


panel_df <- raw_df %>%
  pivot_longer(
    cols = c(定西, 兰州, 天水, 白银, 武威, 平凉, 陇南),
    names_to = "city",
    values_to = "y"
  ) %>%
  mutate(
    log_y = log(y)
  ) %>%
  arrange(city, year)

# 检查log转换
if (any(!is.finite(panel_df$log_y))) {
  stop("存在非正数或非有限值，请检查原始数据。")
}

ctrl_cities <- c("天水", "白银", "武威", "平凉", "陇南")

# ==============================
# 2. 兰州模型
# ==============================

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
  log_y ~ time + post + time_post +
    treat_time + treat_post + treat_time_post | city,
  data = dt_lz,
  vcov = "hetero"
)

summary(mod_lz_extended)


# ==============================
# 3. 定西模型
# ==============================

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
  log_y ~ time + post + time_post +
    treat_time + treat_post + treat_time_post | city,
  data = dt_dx,
  vcov = "hetero"
)

summary(mod_dx_extended)


# ==============================
# 4. 合并模型对象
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
# 5. 提取回归系数和95%CI
# ==============================

for (tc in names(model_list)) {
  
  mod <- model_list[[tc]]
  
  coef_tb <- coeftable(mod) %>%
    as_tibble(rownames = "term")
  
  ci_tb <- confint(
    mod,
    vcov = vcov(mod)
  ) %>%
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
# 6. 提取核心结果并转换为百分比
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
    
    # Log模型原始系数
    beta_log = Estimate,
    
    # 转换为相对变化百分比
    relative_change = (exp(beta_log) - 1) * 100,
    
    # 95%CI转换为百分比
    relative_ci_low = (exp(ci_low) - 1) * 100,
    relative_ci_high = (exp(ci_high) - 1) * 100,
    
    # 保留小数位数
    estimate = round(beta_log, 4),
    se = round(`Std. Error`, 4),
    
    relative_change = round(relative_change, 2),
    relative_ci_low = round(relative_ci_low, 2),
    relative_ci_high = round(relative_ci_high, 2),
    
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
      "[", relative_ci_low, ", ",
      relative_ci_high, "]"
    ),
    
    term_label = case_when(
      term == "treat_time" ~ "Pre-intervention slope difference",
      term == "treat_post" ~ "Level change",
      term == "treat_time_post" ~ "Slope change"
    )
  ) %>%
  select(
    treat_city,
    policy_year,
    term_label,
    estimate,
    se,
    relative_change,
    ci_text,
    p_sig
  ) %>%
  arrange(
    factor(treat_city, levels = c("兰州", "定西")),
    factor(
      term_label,
      levels = c(
        "Pre-intervention slope difference",
        "Level change",
        "Slope change"
      )
    )
  )

# 查看结果
print(cits_out)


# ==============================
# 7. 导出Excel
# ==============================

openxlsx::write.xlsx(
  cits_out,
  "Log-CITS analysis for traditional Chinese medicine practitioners in Lanzhou and Dingxi.xlsx",
  overwrite = TRUE
)

