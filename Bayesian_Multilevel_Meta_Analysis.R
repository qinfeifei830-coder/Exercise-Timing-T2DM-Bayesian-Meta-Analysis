# =============================================================================
# 急性运动血糖结局贝叶斯三层 Meta 分析
# 完整中文注释与论文发表导向版本
#
# 主要输出内容：
#   1）贝叶斯合并标准化均数差（SMD；Hedges' g）及其 95% 可信区间（CrI）
#   2）第二层与第三层异质性参数（tau 和 tau^2）
#   3）多层次 I^2 估计值
#   4）后验预测检验（仅输出 PNG）
#   5）传统期刊样式森林图：单个效应量 SMD + 95% CI，合并行为贝叶斯总体效应 + 95% CrI（仅输出 PNG）
#   6）贝叶斯功效渐变漏斗图（Sports Medicine / BJSM 风格，仅输出 PNG）
#   7）贝叶斯 Egger 型小样本效应分析
#   8）LOO / Pareto-k 影响诊断
#   9）删除 Pareto-k > 0.7 观测值后的敏感性分析
#
# 重要说明：
#   - 本代码假定负的 Hedges' g 表示干预组对应血糖结局值低于
#     对照组。
#   - 对交叉/配对试验采用受试者内相关 r = 0.50 的配对效应量计算。
#   - 抽样方差-协方差矩阵 V（研究内 rho = 0.50）通过 fcor(V) 纳入似然；
#     固定 sigma = 1，使实际抽样协方差恰为 V，不额外估计残差标准差。
#   - 第三层 = 研究层面（studyid）
#   - 第二层 = 效应量层面（effectid）
#   - 所有图片均仅以高分辨率 PNG 格式输出。
# =============================================================================


# =============================================================================
# 0. 加载程序包与全局参数设置
# =============================================================================

# 数据读取
library(readxl)

# 效应量计算
library(metafor)

# 贝叶斯模型拟合
library(brms)
library(posterior)

# 数据整理
library(dplyr)
library(tidyr)

# 绘图
library(ggplot2)

# 留一法交叉验证 / Pareto-k 诊断
library(loo)


# =============================================================================
# Stan 编译前的连接/输出环境清理
# =============================================================================
# 说明：
#   “Error in sink(): invalid connection”通常发生在 Stan 编译阶段的
#   输出连接异常。下面只清理非标准的 sink 重定向，不改变模型、先验或数据。
#   Windows 下同时将 make 设为单线程，减少编译阶段连接/并行冲突。

clear_stan_io <- function() {
  # 清理 output sink（若之前某次运行中断，可能残留重定向）。
  n_out <- tryCatch(
    sink.number(type = "output"),
    error = function(e) 0L
  )

  if (is.finite(n_out) && n_out > 0L) {
    for (i in seq_len(n_out)) {
      try(
        sink(NULL, type = "output"),
        silent = TRUE
      )
    }
  }

  # message 的标准连接应为 2（stderr）；若被重定向，则尝试恢复。
  msg_con <- tryCatch(
    sink.number(type = "message"),
    error = function(e) 2L
  )

  if (is.finite(msg_con) && msg_con != 2L) {
    try(
      sink(NULL, type = "message"),
      silent = TRUE
    )
  }

  invisible(gc())
}

# 每次 brms 拟合前都先清理一次连接状态。
safe_brm <- function(...) {
  clear_stan_io()
  brms::brm(...)
}

clear_stan_io()

# 避免 Windows 下 make 的并行编译造成额外连接问题；
# 这只影响 C++ 编译，不影响后面的 4 条 MCMC chains 并行抽样。
if (.Platform$OS.type == "windows") {
  Sys.setenv(MAKEFLAGS = "-j1")
}

# 缓存已编译的 Stan 模型，减少重复编译。
if (requireNamespace("rstan", quietly = TRUE)) {
  rstan::rstan_options(auto_write = TRUE)
}

# 可选的 Windows Rtools 预检查；如果 pkgbuild 已安装则给出明确提示。
if (.Platform$OS.type == "windows" &&
    requireNamespace("pkgbuild", quietly = TRUE)) {

  build_tools_ok <- tryCatch(
    pkgbuild::has_build_tools(debug = FALSE),
    error = function(e) NA
  )

  if (identical(build_tools_ok, FALSE)) {
    warning(
      "未检测到可用的 Windows C++ build tools。",
      "如果 Stan 仍在 Compiling Stan program... 阶段报错，请检查当前 R 版本对应的 Rtools。"
    )
  }
}


# -----------------------------------------------------------------------------
# 可重复性参数设置
# -----------------------------------------------------------------------------

# 固定随机种子，以保证后验抽样及相关操作具有可重复性。
SEED <- 2026

# 设定结局名称，用于输出文件名及图形标签。
OUTCOME_NAME <- "Glycemic Variability, Peaks"

# 设定输入的 Excel 文件及工作表名称。
DATA_FILE <- "Chronic.xlsx"
DATA_SHEET <- "Glycemic Variability, Peaks"

# 创建专门的结果输出文件夹。
# 本代码生成的所有图片均以 PNG 格式保存在该文件夹中。
OUTPUT_DIR <- "Glycemic Variability, Peaks"

if (!dir.exists(OUTPUT_DIR)) {
  dir.create(
    OUTPUT_DIR,
    recursive = TRUE
  )
}

set.seed(SEED)


# =============================================================================
# 1. 读取原始数据
# =============================================================================

raw_data <- read_excel(
  path = DATA_FILE,
  sheet = DATA_SHEET
)


# -----------------------------------------------------------------------------
# 检查数据中是否包含分析所需的全部变量
# -----------------------------------------------------------------------------

required_columns <- c(
  "author",
  "studyid",
  "effectid",
  "int_mean",
  "int_sd",
  "int_samplesize",
  "con_mean",
  "con_sd",
  "con_samplesize"
)

missing_columns <- setdiff(
  required_columns,
  names(raw_data)
)

if (length(missing_columns) > 0) {
  stop(
    paste0(
      "The following required columns are missing from the dataset: ",
      paste(missing_columns, collapse = ", ")
    )
  )
}


# =============================================================================
# 2. 计算效应量
# =============================================================================

# 标准化均数差（SMD；Hedges' g）的定义：
#   yi = 干预组均值 - 对照组均值
#
# 因此：
#   Hedges' g < 0  -> 干预组对应血糖结局值低于对照组
#   Hedges' g > 0  -> 干预组对应血糖结局值高于对照组
#
# 根据试验设计分别计算独立样本或配对样本的小样本校正效应量。
# 两者均以边际 SD 标准化，效应方向仍为 Intervention - Control。

# 配对/交叉试验的受试者内相关系数（主分析）。
R_WITHIN <- 0.50

# 若 Excel 没有明确的文字型试验设计列，请在这里填写经核对的全部
# 交叉/配对试验 studyid（如 c("1", "3")）；其他研究须确认均为平行试验。
# NULL 表示从设计列自动识别；不根据两组样本量相等来推断设计。
CROSSOVER_STUDYIDS <- NULL

calculate_hedges_g <- function(dat, r = R_WITHIN,
                               crossover_ids = CROSSOVER_STUDYIDS) {
  if (!is.numeric(r) || length(r) != 1L || !is.finite(r) || abs(r) >= 1) {
    stop("Within-participant correlation r must be between -1 and 1.")
  }
  if (!is.null(crossover_ids)) {
    if (!"studyid" %in% names(dat) || anyNA(dat$studyid)) {
      stop("A non-missing studyid column is required for manual design coding.")
    }
    if (any(!as.character(crossover_ids) %in% as.character(dat$studyid))) {
      stop("Some CROSSOVER_STUDYIDS are not present in the current worksheet.")
    }
    paired <- as.character(dat$studyid) %in% as.character(crossover_ids)
  } else {
    # 兼容不同表头的空格、下划线和大小写；只识别含义明确的文字编码。
    normalized_names <- gsub("[^a-z0-9]", "", tolower(names(dat)))
    design_candidates <- c("exactstudydesign", "trialdesign", "studydesign",
                           "design", "randomizeddesign", "randomisationdesign",
                           "randomizationdesign", "trialdesigncoded",
                           "studydesigncoded", "designcoded")
    design_cols <- match(design_candidates, normalized_names, nomatch = 0L)
    design_cols <- unique(design_cols[design_cols > 0L])
    if (!length(design_cols)) {
      stop("No trial-design column found. Add Trial_design with Crossover/Parallel values, or specify all CROSSOVER_STUDYIDS after checking the original trials.")
    }
    resolved <- FALSE
    for (j in design_cols) {
      design <- tolower(trimws(as.character(dat[[j]])))
      is_paired <- !is.na(design) & grepl("cross[[:space:]_-]*over|paired|within[[:space:]_-]*(subject|participant)|repeated[[:space:]_-]*measure", design)
      is_parallel <- !is.na(design) & grepl("parallel|independent|between[[:space:]_-]*(subject|participant)", design)
      if (all(xor(is_paired, is_parallel))) {
        paired <- is_paired
        resolved <- TRUE
        break
      }
    }
    if (!resolved) {
      stop("Trial design is missing, ambiguous, or numerically coded. Use explicit Crossover/Parallel values or verified CROSSOVER_STUDYIDS; acute/chronic labels alone do not establish design.")
    }
  }

  # 平行试验：原有独立样本 Hedges' g 计算方法保持不变。
  dat$yi <- NA_real_
  dat$vi <- NA_real_
  if (any(!paired)) {
    idx <- which(!paired)
    es_parallel <- metafor::escalc(
      measure = "SMD",
      m1i = dat$int_mean[idx], sd1i = dat$int_sd[idx], n1i = dat$int_samplesize[idx],
      m2i = dat$con_mean[idx], sd2i = dat$con_sd[idx], n2i = dat$con_samplesize[idx],
      correct = TRUE
    )
    dat$yi[idx] <- es_parallel$yi
    dat$vi[idx] <- es_parallel$vi
  }

  # 交叉/配对试验：以两条件的边际合并 SD 标准化，进行小样本校正；
  # SMCRP 的抽样方差显式考虑受试者内相关 r，避免按独立样本处理。
  if (any(paired)) {
    idx <- which(paired)
    n_int <- dat$int_samplesize[idx]
    n_con <- dat$con_samplesize[idx]
    if (anyNA(n_int) || anyNA(n_con) || any(!is.finite(n_int)) ||
        any(!is.finite(n_con)) || any(n_int != n_con) ||
        any(n_int < 2) || any(n_int != floor(n_int))) {
      stop("Paired contrasts require the same verified number of complete pairs in both conditions (n >= 2). Check paired sample sizes before proceeding.")
    }
    es_paired <- metafor::escalc(
      measure = "SMCRP",
      m1i = dat$int_mean[idx], sd1i = dat$int_sd[idx],
      m2i = dat$con_mean[idx], sd2i = dat$con_sd[idx],
      ni = n_int, ri = rep(r, length(idx)),
      correct = TRUE
    )
    dat$yi[idx] <- es_paired$yi
    dat$vi[idx] <- es_paired$vi
  }
  cat("Parallel effect sizes:", sum(!paired),
      "; paired effect sizes:", sum(paired), "; r =", r, "\n")
  dat
}

df_es <- calculate_hedges_g(raw_data)


# -----------------------------------------------------------------------------
# 整理最终用于分析的数据集
# -----------------------------------------------------------------------------

my_data <- df_es %>%
  mutate(
    # 计算每个效应量的抽样标准误。
    sei = sqrt(vi),

    # 将分组变量转换为因子，以提高模型设置的清晰性和稳健性。
    studyid = factor(studyid),
    effectid = factor(effectid)
  )


# 删除无法进入贝叶斯模型的无效数据行。
# 同时确保后续森林图使用的数据行数量及顺序与
# 模型拟合时使用的数据完全一致。
valid_row <- with(
  my_data,
  is.finite(yi) &
    is.finite(vi) &
    vi > 0 &
    !is.na(sei) &
    !is.na(studyid) &
    !is.na(effectid) &
    !is.na(author)
)

if (any(!valid_row)) {
  warning(
    sum(!valid_row),
    " row(s) were removed because yi/vi/grouping variables were missing or invalid."
  )

  my_data <- my_data[valid_row, , drop = FALSE]
}

# 删除数据剔除后未被使用的因子水平。
my_data <- droplevels(my_data)

# 研究内效应量之间假设抽样误差相关系数 rho = 0.50；不同研究之间为 0。
RHO_WITHIN <- 0.50

build_sampling_V <- function(dat, rho = RHO_WITHIN) {
  if (!is.numeric(rho) || length(rho) != 1L || !is.finite(rho) ||
      rho < 0 || rho >= 1) {
    stop("Within-study sampling correlation rho must be in [0, 1).")
  }
  if (anyNA(dat$studyid) || any(!is.finite(dat$vi)) || any(dat$vi <= 0)) {
    stop("V requires non-missing studyid and positive finite sampling variances.")
  }
  same_study <- outer(as.character(dat$studyid), as.character(dat$studyid), "==")
  V <- rho * outer(sqrt(dat$vi), sqrt(dat$vi)) * same_study
  diag(V) <- dat$vi
  # 检查正定性；不修改原始抽样方差，不自动修补不合法的矩阵。
  chol(V)
  V
}

V <- build_sampling_V(my_data)
cat("Sampling covariance matrix V:", nrow(V), "x", ncol(V),
    "; rho =", RHO_WITHIN, "\n")

cat("\n============================================================\n")
cat("Analysis dataset\n")
cat("============================================================\n")
cat("Number of effect sizes:", nrow(my_data), "\n")
cat("Number of studies:", nlevels(my_data$studyid), "\n")
cat("Number of effect-size levels:", nlevels(my_data$effectid), "\n")


# =============================================================================
# 3. 设置贝叶斯先验分布
# =============================================================================

# 截距先验：
#   截距对应总体合并 SMD（Hedges' g）。
#
# 随机效应标准差先验：
#   该先验同时应用于研究层面和效应量层面的随机效应标准差。
#
# 以下先验设置与原始代码保持一致。

priors <- c(
  prior(
    normal(0, 10),
    class = "Intercept"
  ),
  prior(
    student_t(3, 0, 5),
    class = "sd"
  ),
  prior(constant(1), class = "sigma")
)


# =============================================================================
# 4. 拟合贝叶斯三层 Meta 分析模型
# =============================================================================

# 模型结构：
#
# yi ~ 1 + (1 | studyid) + (1 | effectid) + fcor(V)
# yi | mu, V ~ MVN(mu, V)
#
# 参数解释：
#   Intercept          = 总体合并 SMD（Hedges' g）
#   studyid 随机效应 SD  = 第三层（研究间）异质性
#   effectid 随机效应 SD = 第二层（效应量层面）异质性
#
# fcor(V) 使用 sigma^2 * V 作为抽样协方差；固定 sigma = 1，
# 因此 V 直接进入多元正态似然，不额外估计残差方差。

full.model <- safe_brm(
  formula =
    yi ~
      1 +
      (1 | studyid) +
      (1 | effectid) +
      fcor(V),

  data = my_data,
  data2 = list(V = V),

  family = gaussian(),

  prior = priors,

  # MCMC 抽样参数设置
  chains = 4,
  iter = 6000,
  warmup = 3000,
  cores = 4,

  seed = SEED,

  # 采用较保守的采样控制参数，以降低发散转移的风险。
  control = list(
    adapt_delta = 0.99,
    max_treedepth = 15
  ),

  # 保存全部参数，以便后续需要时执行 LOO 矩匹配等操作。
  # 此设置不会改变模型本身的统计含义。
  save_pars = save_pars(
    all = TRUE
  ),

  refresh = 500
)


# 输出完整模型结果，包括 Rhat 和有效样本量等 MCMC 诊断指标。
cat("\n============================================================\n")
cat("Bayesian three-level meta-analysis\n")
cat("============================================================\n")
print(full.model)


# =============================================================================
# 5. 提取后验抽样结果
# =============================================================================

draws <- posterior::as_draws_df(
  full.model
)


# =============================================================================
# 6. 汇总贝叶斯总体效应
# =============================================================================

# 总体合并效应由参数
# b_Intercept 的后验分布表示。

pooled_result <- data.frame(
  Mean = mean(
    draws$b_Intercept
  ),

  Median = median(
    draws$b_Intercept
  ),

  Lower_95CrI = unname(
    quantile(
      draws$b_Intercept,
      probs = 0.025
    )
  ),

  Upper_95CrI = unname(
    quantile(
      draws$b_Intercept,
      probs = 0.975
    )
  ),

  # Hedges' g < 0 的后验概率。
  Pr_Hedges_g_less_than_0 = mean(
    draws$b_Intercept < 0
  ),

  # Hedges' g > 0 的后验概率。
  Pr_Hedges_g_greater_than_0 = mean(
    draws$b_Intercept > 0
  )
)

cat("\n============================================================\n")
cat("Pooled Bayesian effect\n")
cat("============================================================\n")
print(pooled_result)


# =============================================================================
# 7. 贝叶斯异质性参数：tau 与 tau^2
# =============================================================================

# 第三层 = 研究间异质性。
draws$tau_level3 <- draws$sd_studyid__Intercept
draws$tau2_level3 <- draws$tau_level3^2

# 第二层 = 不同效应量层面之间的异质性。
draws$tau_level2 <- draws$sd_effectid__Intercept
draws$tau2_level2 <- draws$tau_level2^2


heterogeneity_result <- data.frame(
  Parameter = c(
    "Level 2 tau",
    "Level 2 tau^2",
    "Level 3 tau",
    "Level 3 tau^2"
  ),

  Median = c(
    median(draws$tau_level2),
    median(draws$tau2_level2),
    median(draws$tau_level3),
    median(draws$tau2_level3)
  ),

  Lower_95CrI = c(
    unname(quantile(draws$tau_level2, 0.025)),
    unname(quantile(draws$tau2_level2, 0.025)),
    unname(quantile(draws$tau_level3, 0.025)),
    unname(quantile(draws$tau2_level3, 0.025))
  ),

  Upper_95CrI = c(
    unname(quantile(draws$tau_level2, 0.975)),
    unname(quantile(draws$tau2_level2, 0.975)),
    unname(quantile(draws$tau_level3, 0.975)),
    unname(quantile(draws$tau2_level3, 0.975))
  )
)

cat("\n============================================================\n")
cat("Heterogeneity estimates\n")
cat("============================================================\n")
print(heterogeneity_result)


# =============================================================================
# 8. 贝叶斯多层次 I^2
# =============================================================================

# -----------------------------------------------------------------------------
# 8.1 计算典型抽样方差
# -----------------------------------------------------------------------------

# 根据完整的抽样方差-协方差矩阵构建广义逆方差权重。
W <- chol2inv(chol(V))

# 构建仅包含截距项的设计矩阵。
X <- matrix(
  1,
  nrow = nrow(my_data),
  ncol = 1
)

# 构建用于计算典型抽样方差的投影矩阵。
XtWX_inv <- solve(
  t(X) %*%
    W %*%
    X
)

P <- W -
  W %*%
  X %*%
  XtWX_inv %*%
  t(X) %*%
  W

# 计算用于 I^2 分母中的典型抽样方差。
v_typical <- (
  nrow(my_data) - ncol(X)
) /
  sum(
    diag(P)
  )

cat("\nTypical sampling variance =", v_typical, "\n")


# -----------------------------------------------------------------------------
# 8.2 对每一次后验抽样分别计算第二层、第三层及总 I^2
# -----------------------------------------------------------------------------

draws <- draws %>%
  mutate(
    total_variance =
      tau2_level2 +
      tau2_level3 +
      v_typical,

    # 总变异中可归因于第二层异质性的百分比。
    I2_level2 =
      100 *
      tau2_level2 /
      total_variance,

    # 总变异中可归因于第三层异质性的百分比。
    I2_level3 =
      100 *
      tau2_level3 /
      total_variance,

    # 总变异中可归因于全部真实异质性的百分比。
    I2_total =
      100 *
      (
        tau2_level2 +
        tau2_level3
      ) /
      total_variance
  )


# -----------------------------------------------------------------------------
# 8.3 汇总 I^2 的后验分布
# -----------------------------------------------------------------------------

I2_result <- data.frame(
  Parameter = c(
    "I^2 Level 2",
    "I^2 Level 3",
    "I^2 Total"
  ),

  Median = c(
    median(draws$I2_level2),
    median(draws$I2_level3),
    median(draws$I2_total)
  ),

  Lower_95CrI = c(
    unname(quantile(draws$I2_level2, 0.025)),
    unname(quantile(draws$I2_level3, 0.025)),
    unname(quantile(draws$I2_total, 0.025))
  ),

  Upper_95CrI = c(
    unname(quantile(draws$I2_level2, 0.975)),
    unname(quantile(draws$I2_level3, 0.975)),
    unname(quantile(draws$I2_total, 0.975))
  )
)

cat("\n============================================================\n")
cat("Multilevel I^2\n")
cat("============================================================\n")
print(I2_result)



# =============================================================================
# 8A. 补充分析：ln RoM（log Ratio of Means）
# =============================================================================
#
# 目的：
#   主分析使用 SMD（Hedges' g），便于合并不同量纲的连续结局；
#   为了提高临床/实际解释性，这里额外计算均值比的自然对数 ln RoM。
#
# 定义：
#   ln RoM = log(干预组均值 / 对照组均值)
#
# 对于本血糖结局，数值越低通常表示越有利，因此：
#   ln RoM < 0  -> 干预组均值低于对照组，方向有利
#   ln RoM = 0  -> 两组均值相同
#   ln RoM > 0  -> 干预组均值高于对照组，方向不利
#
# 反变换：
#   RoM = exp(ln RoM)
#   百分比变化 = [exp(ln RoM) - 1] × 100%
#
# 例如：
#   ln RoM = -0.020
#   RoM = exp(-0.020) ≈ 0.980
#   即干预组均值约比对照组低 2.0%。
#
# 说明：
#   metafor::escalc(measure = "ROM") 返回的效应量本身就是 ln RoM。
#   这里采用与三层 Meta 分析相匹配的多层随机效应结构，
#   并额外给出 95% CI、p 值、总 I^2、RoM 及百分比变化。
# =============================================================================


# -----------------------------------------------------------------------------
# 8A.1 准备 ln RoM 数据
# -----------------------------------------------------------------------------

# RoM 要求两组均值均为正数，因为需要进行对数变换。
# 同时要求均值、SD 和样本量均为有限且有效的正数。
rom_valid <- with(
  my_data,
  is.finite(int_mean) &
    is.finite(con_mean) &
    is.finite(int_sd) &
    is.finite(con_sd) &
    is.finite(int_samplesize) &
    is.finite(con_samplesize) &
    int_mean > 0 &
    con_mean > 0 &
    int_sd >= 0 &
    con_sd >= 0 &
    int_samplesize > 0 &
    con_samplesize > 0
)

if (any(!rom_valid)) {
  warning(
    sum(!rom_valid),
    " row(s) were excluded from the supplementary ln RoM analysis ",
    "because means were non-positive or required values were invalid."
  )
}

rom_input <- my_data[
  rom_valid,
  ,
  drop = FALSE
]

if (nrow(rom_input) < 2) {
  stop(
    "Fewer than two valid effect sizes are available for the ln RoM analysis."
  )
}


# 为避免覆盖主分析中的 yi 和 vi，先删除这些列后再重新计算 ROM。
rom_input_es <- rom_input %>%
  select(
    -any_of(
      c(
        "yi",
        "vi",
        "sei",
        "Pareto_k",
        "sei_c"
      )
    )
  )


# -----------------------------------------------------------------------------
# 8A.2 计算每个效应量的 ln RoM 及抽样方差
# -----------------------------------------------------------------------------

rom_data <- metafor::escalc(
  measure = "ROM",
  m1i = int_mean,
  sd1i = int_sd,
  n1i = int_samplesize,
  m2i = con_mean,
  sd2i = con_sd,
  n2i = con_samplesize,
  data = rom_input_es
) %>%
  rename(
    yi_rom = yi,
    vi_rom = vi
  ) %>%
  mutate(
    sei_rom = sqrt(vi_rom),

    # 构建研究内唯一的效应量编号，确保第二层效应量正确嵌套于研究内。
    effect_uid_rom = interaction(
      studyid,
      effectid,
      drop = TRUE
    )
  )


# 删除任何因数值问题而无法进入模型的效应量。
rom_model_valid <- with(
  rom_data,
  is.finite(yi_rom) &
    is.finite(vi_rom) &
    vi_rom > 0 &
    !is.na(studyid) &
    !is.na(effect_uid_rom)
)

if (any(!rom_model_valid)) {
  warning(
    sum(!rom_model_valid),
    " additional row(s) were removed because ln RoM or its variance was invalid."
  )

  rom_data <- rom_data[
    rom_model_valid,
    ,
    drop = FALSE
  ]
}

rom_data <- droplevels(
  rom_data
)

if (nrow(rom_data) < 2) {
  stop(
    "Fewer than two valid effect sizes remain after calculating ln RoM."
  )
}


cat("\n============================================================\n")
cat("Supplementary ln RoM analysis dataset\n")
cat("============================================================\n")
cat("Number of effect sizes:", nrow(rom_data), "\n")
cat(
  "Number of studies:",
  length(unique(rom_data$studyid)),
  "\n"
)


# -----------------------------------------------------------------------------
# 8A.3 拟合三层随机效应 ln RoM Meta 分析
# -----------------------------------------------------------------------------
#
# 这里使用 frequentist rma.mv，目的是直接生成与常见论文写法一致的：
#   ln RoM、95% CI、p 值和 I^2。
#
# 随机效应结构：
#   Level 3 = studyid（研究间）
#   Level 2 = effect_uid_rom（同一研究内多个效应量）
#
# test = "t" 使用 t 检验形式计算总体效应的显著性。

rom.model <- metafor::rma.mv(
  yi = yi_rom,
  V = vi_rom,
  random = ~ 1 | studyid / effect_uid_rom,
  method = "REML",
  test = "t",
  data = rom_data
)


cat("\n============================================================\n")
cat("Three-level ln RoM meta-analysis\n")
cat("============================================================\n")
print(
  rom.model
)


# -----------------------------------------------------------------------------
# 8A.4 提取 ln RoM、95% CI 和 p 值
# -----------------------------------------------------------------------------

rom_ln_estimate <- as.numeric(
  coef(rom.model)[1]
)

rom_ln_lower <- as.numeric(
  rom.model$ci.lb[1]
)

rom_ln_upper <- as.numeric(
  rom.model$ci.ub[1]
)

rom_p_value <- as.numeric(
  rom.model$pval[1]
)


# -----------------------------------------------------------------------------
# 8A.5 将 ln RoM 反变换为 RoM 和百分比变化
# -----------------------------------------------------------------------------

rom_ratio <- exp(
  rom_ln_estimate
)

rom_ratio_lower <- exp(
  rom_ln_lower
)

rom_ratio_upper <- exp(
  rom_ln_upper
)

# 有符号百分比变化：
#   < 0 表示干预组均值更低；
#   > 0 表示干预组均值更高。
rom_percent_change <- (
  rom_ratio - 1
) * 100

rom_percent_lower <- (
  rom_ratio_lower - 1
) * 100

rom_percent_upper <- (
  rom_ratio_upper - 1
) * 100


# -----------------------------------------------------------------------------
# 8A.6 计算三层模型的 I^2
# -----------------------------------------------------------------------------
#
# 与前面 SMD 主分析保持同样的思想：
#   I^2 = 真实异质性方差 /（真实异质性方差 + 典型抽样方差）
#
# rma.mv() 的 sigma2：
#   sigma2[1] = Level 3（studyid）方差
#   sigma2[2] = Level 2（研究内效应量）方差

W_rom <- diag(
  1 / rom_data$vi_rom
)

X_rom <- matrix(
  1,
  nrow = nrow(rom_data),
  ncol = 1
)

XtWX_inv_rom <- solve(
  t(X_rom) %*%
    W_rom %*%
    X_rom
)

P_rom <- W_rom -
  W_rom %*%
  X_rom %*%
  XtWX_inv_rom %*%
  t(X_rom) %*%
  W_rom

v_typical_rom <- (
  nrow(rom_data) - ncol(X_rom)
) /
  sum(
    diag(P_rom)
  )


rom_sigma2 <- as.numeric(
  rom.model$sigma2
)

# 正常三层模型应有两个方差分量。
# 为提高代码稳健性，若模型返回少于两个分量，则缺失层按 0 处理。
rom_tau2_level3 <- ifelse(
  length(rom_sigma2) >= 1,
  rom_sigma2[1],
  0
)

rom_tau2_level2 <- ifelse(
  length(rom_sigma2) >= 2,
  rom_sigma2[2],
  0
)

rom_total_heterogeneity <- (
  rom_tau2_level3 +
    rom_tau2_level2
)

rom_I2_level3 <- 100 *
  rom_tau2_level3 /
  (
    rom_total_heterogeneity +
      v_typical_rom
  )

rom_I2_level2 <- 100 *
  rom_tau2_level2 /
  (
    rom_total_heterogeneity +
      v_typical_rom
  )

rom_I2_total <- 100 *
  rom_total_heterogeneity /
  (
    rom_total_heterogeneity +
      v_typical_rom
  )


# -----------------------------------------------------------------------------
# 8A.7 整理并输出补充 ln RoM 结果
# -----------------------------------------------------------------------------

rom_result <- data.frame(
  Effect_sizes = nrow(
    rom_data
  ),

  Studies = length(
    unique(
      rom_data$studyid
    )
  ),

  ln_RoM = rom_ln_estimate,
  Lower_95CI_ln_RoM = rom_ln_lower,
  Upper_95CI_ln_RoM = rom_ln_upper,
  p_value = rom_p_value,

  RoM = rom_ratio,
  Lower_95CI_RoM = rom_ratio_lower,
  Upper_95CI_RoM = rom_ratio_upper,

  Percent_change = rom_percent_change,
  Lower_95CI_percent_change = rom_percent_lower,
  Upper_95CI_percent_change = rom_percent_upper,

  tau2_Level2 = rom_tau2_level2,
  tau2_Level3 = rom_tau2_level3,

  I2_Level2 = rom_I2_level2,
  I2_Level3 = rom_I2_level3,
  I2_Total = rom_I2_total,

  Typical_sampling_variance = v_typical_rom
)


cat("\n============================================================\n")
cat("Supplementary ln RoM summary\n")
cat("============================================================\n")
print(
  rom_result
)


# -----------------------------------------------------------------------------
# 8A.8 自动生成可直接写入论文的结果句
# -----------------------------------------------------------------------------

# p 值格式
rom_p_text <- if (
  is.finite(rom_p_value) &&
  rom_p_value < 0.0001
) {
  "< 0.0001"
} else {
  paste0(
    "= ",
    sprintf(
      "%.4f",
      rom_p_value
    )
  )
}


# 百分比变化的自然语言解释
if (rom_percent_change < 0) {

  rom_change_text_cn <- paste0(
    "干预组均值较对照组低约 ",
    sprintf(
      "%.1f",
      abs(rom_percent_change)
    ),
    "%"
  )

  rom_change_text_en <- paste0(
    sprintf(
      "%.1f",
      abs(rom_percent_change)
    ),
    "% lower mean in the intervention group than in the control group"
  )

} else if (rom_percent_change > 0) {

  rom_change_text_cn <- paste0(
    "干预组均值较对照组高约 ",
    sprintf(
      "%.1f",
      abs(rom_percent_change)
    ),
    "%"
  )

  rom_change_text_en <- paste0(
    sprintf(
      "%.1f",
      abs(rom_percent_change)
    ),
    "% higher mean in the intervention group than in the control group"
  )

} else {

  rom_change_text_cn <- "两组均值基本相同"
  rom_change_text_en <- "essentially identical means between groups"
}


rom_sentence_cn <- paste0(
  "为便于解释，补充的 ln RoM 分析显示，ln RoM = ",
  sprintf(
    "%.3f",
    rom_ln_estimate
  ),
  "（95% CI：",
  sprintf(
    "%.3f",
    rom_ln_lower
  ),
  " 至 ",
  sprintf(
    "%.3f",
    rom_ln_upper
  ),
  "；p ",
  rom_p_text,
  "），I² = ",
  sprintf(
    "%.2f",
    rom_I2_total
  ),
  "%。反变换后 RoM = ",
  sprintf(
    "%.3f",
    rom_ratio
  ),
  "（95% CI：",
  sprintf(
    "%.3f",
    rom_ratio_lower
  ),
  " 至 ",
  sprintf(
    "%.3f",
    rom_ratio_upper
  ),
  "），即",
  rom_change_text_cn,
  "。对于本血糖结局，负的 ln RoM 表示干预后结局值降低，方向有利。"
)


rom_sentence_en <- paste0(
  "For ease of interpretation, a supplementary ln RoM analysis yielded ",
  "ln RoM = ",
  sprintf(
    "%.3f",
    rom_ln_estimate
  ),
  " (95% CI ",
  sprintf(
    "%.3f",
    rom_ln_lower
  ),
  " to ",
  sprintf(
    "%.3f",
    rom_ln_upper
  ),
  "; p ",
  rom_p_text,
  "), with I² = ",
  sprintf(
    "%.2f",
    rom_I2_total
  ),
  "%. Back-transformation gave a RoM of ",
  sprintf(
    "%.3f",
    rom_ratio
  ),
  " (95% CI ",
  sprintf(
    "%.3f",
    rom_ratio_lower
  ),
  " to ",
  sprintf(
    "%.3f",
    rom_ratio_upper
  ),
  "), corresponding to a ",
  rom_change_text_en,
  ". For this glycaemic outcome, a negative ln RoM indicates a favourable reduction following the intervention."
)


cat("\n============================================================\n")
cat("Manuscript-ready ln RoM sentence (Chinese)\n")
cat("============================================================\n")
cat(
  rom_sentence_cn,
  "\n"
)

cat("\n============================================================\n")
cat("Manuscript-ready ln RoM sentence (English)\n")
cat("============================================================\n")
cat(
  rom_sentence_en,
  "\n"
)


# -----------------------------------------------------------------------------
# 8A.9 保存 ln RoM 结果
# -----------------------------------------------------------------------------

write.csv(
  rom_result,
  file = file.path(
    OUTPUT_DIR,
    "Supplementary_lnRoM_results.csv"
  ),
  row.names = FALSE
)

writeLines(
  c(
    rom_sentence_cn,
    "",
    rom_sentence_en
  ),
  con = file.path(
    OUTPUT_DIR,
    "Supplementary_lnRoM_manuscript_sentence.txt"
  ),
  useBytes = TRUE
)

cat(
  "\nSupplementary ln RoM results saved to:\n",
  file.path(
    OUTPUT_DIR,
    "Supplementary_lnRoM_results.csv"
  ),
  "\n"
)

cat(
  "\nManuscript-ready ln RoM sentences saved to:\n",
  file.path(
    OUTPUT_DIR,
    "Supplementary_lnRoM_manuscript_sentence.txt"
  ),
  "\n"
)



# =============================================================================
# 9. 后验预测检验
#    输出格式：仅 PNG
# =============================================================================

# dens_overlay 用于比较真实观测效应量（y）的密度曲线与
# 后验预测分布生成数据（yrep）的密度曲线。
#
# 如果后验预测分布能够大体复现真实数据的分布形态，
# 通常说明模型的后验预测拟合较为合理。

set.seed(SEED)

p_ppc <- pp_check(
  full.model,
  type = "dens_overlay",
  ndraws = 100
) +
  labs(
    title = "Posterior Predictive Check",
    subtitle = "Acute Glycemic Outcomes"
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      hjust = 0.5
    )
  )


# 图片仅保存为 PNG 格式。
ggsave(
  filename = file.path(
    OUTPUT_DIR,
    "Glycemic_Posterior_Predictive_Check.png"
  ),
  plot = p_ppc,
  device = "png",
  width = 8,
  height = 6,
  units = "in",
  dpi = 600,
  bg = "white"
)

cat(
  "\nPosterior predictive check saved to:\n",
  file.path(
    OUTPUT_DIR,
    "Glycemic_Posterior_Predictive_Check.png"
  ),
  "\n"
)


# =============================================================================
# 10. 传统期刊样式森林图
#     单个效应量：观测 SMD（Hedges' g）及 95% CI
#     总体合并行：贝叶斯三层模型总体效应及 95% CrI
#     输出格式：仅 PNG
# =============================================================================

# 说明：
#   1）单个研究/效应量行采用原始观测 Hedges' g（yi）及其常规 95% CI：
#          yi ± 1.96 × SE
#      这样可直接呈现每一个实际效应量，而不是后验收缩后的个体效应。
#   2）最下方菱形仍使用前面 full.model 的贝叶斯总体后验中位数与 95% CrI，
#      因此主分析方法保持不变。
#   3）版式模仿常见期刊森林图：Study + 两组 N/Mean/SD + 中部森林图
#      + 右侧 SMD [95% CI]，并使用浅蓝色交替底纹。


# -----------------------------------------------------------------------------
# 10.1 准备单个效应量的森林图数据
# -----------------------------------------------------------------------------

forest_plot_data <- my_data %>%
  mutate(
    row_id = seq_len(n()),
    author_chr = as.character(author),
    effectid_chr = as.character(effectid),

    # 同一作者存在多个效应量时，用 .effectid 的形式区分，
    # 例如：Wongpipit et al. 2021.1 / 2021.2。
    author_n = ave(
      seq_along(author_chr),
      author_chr,
      FUN = length
    ),
    study_label = ifelse(
      author_n > 1,
      paste0(author_chr, ".", effectid_chr),
      author_chr
    ),

    # 单个效应量的传统 95% CI。
    ci_lb = yi - qnorm(0.975) * sei,
    ci_ub = yi + qnorm(0.975) * sei,

    # 点大小与逆方差权重相关，仅用于视觉展示。
    inv_var_weight = 1 / vi
  )


# 若存在完全重复的 study_label，再自动加后缀以确保每一行标签唯一。
forest_plot_data$study_label <- make.unique(
  forest_plot_data$study_label,
  sep = "."
)


# -----------------------------------------------------------------------------
# 10.2 设置总体贝叶斯合并效应
# -----------------------------------------------------------------------------

# 重要：原来的山脊森林图代码被替换后，pooled_median / pooled_lower /
# pooled_upper 不再在前文自动创建。这里直接从 full.model 的总体截距
# 后验抽样 draws$b_Intercept 中重新提取，避免“找不到对象 pooled_median”。
# 后续漏斗图及其他敏感性分析继续复用这三个对象。
pooled_median <- median(
  draws$b_Intercept,
  na.rm = TRUE
)

pooled_lower <- unname(
  quantile(
    draws$b_Intercept,
    probs = 0.025,
    na.rm = TRUE
  )
)

pooled_upper <- unname(
  quantile(
    draws$b_Intercept,
    probs = 0.975,
    na.rm = TRUE
  )
)

# 主森林图使用同一组总体贝叶斯结果。
forest_pooled_median <- pooled_median
forest_pooled_lower  <- pooled_lower
forest_pooled_upper  <- pooled_upper

forest_prob_benefit <- mean(
  draws$b_Intercept < 0,
  na.rm = TRUE
)

cat("\n============================================================\n")
cat("Pooled effect used in forest plot\n")
cat("============================================================\n")
cat(
  sprintf(
    "Hedges' g = %.3f (95%% CrI %.3f to %.3f); Pr(g < 0) = %.4f\n",
    pooled_median,
    pooled_lower,
    pooled_upper,
    forest_prob_benefit
  )
)


# -----------------------------------------------------------------------------
# 10.3 自动设置横坐标范围与版式
# -----------------------------------------------------------------------------

forest_effect_min <- min(
  forest_plot_data$ci_lb,
  forest_pooled_lower,
  0,
  na.rm = TRUE
)

forest_effect_max <- max(
  forest_plot_data$ci_ub,
  forest_pooled_upper,
  0,
  na.rm = TRUE
)

forest_effect_range <- forest_effect_max - forest_effect_min

if (!is.finite(forest_effect_range) || forest_effect_range <= 0) {
  forest_effect_range <- 1
}

# 给森林图主体留 5% 左右边距。
forest_alim <- c(
  forest_effect_min - 0.05 * forest_effect_range,
  forest_effect_max + 0.05 * forest_effect_range
)

forest_plot_range <- diff(forest_alim)

# xlim 比真正效应范围更宽，用于容纳左侧 Study、N、Mean、SD 等信息列
# 以及右侧效应值和区间文字。
# 压缩左右留白，使 Study、Intervention、Control、森林图区和右侧 CI
# 更接近示例图的紧凑排版。
# 这里不再按 forest_plot_range 做比例缩放定位，
# 而是采用更接近示例图的“固定坐标紧凑布局”。
# 之前之所以你看起来几乎没变，是因为所有列位置都会随着 forest_plot_range 一起被拉伸。
# 仅放宽左侧 Study 标签区域，其他布局保持不变。
# 这样可以避免作者-年份标签与第一列 N 发生拥挤或视觉重叠。
forest_study_x <- forest_alim[1] - 5.95
forest_ilab_xpos <- c(
  forest_alim[1] - 4.15,
  forest_alim[1] - 3.40,
  forest_alim[1] - 2.65,
  forest_alim[1] - 1.70,
  forest_alim[1] - 0.95,
  forest_alim[1] - 0.20
)
forest_annot_x <- forest_alim[2] + 0.72
forest_xlim <- c(
  forest_study_x - 0.18,
  forest_annot_x + 0.70
)

forest_k <- nrow(
  forest_plot_data
)

# 数据保持原 Excel 顺序，从上到下绘制。
forest_rows <- forest_k:1

# 点大小缩放，防止极端权重导致方块过大或过小。
forest_psize <- sqrt(
  forest_plot_data$inv_var_weight /
    max(forest_plot_data$inv_var_weight, na.rm = TRUE)
)

forest_psize <- 0.65 + 1.35 * forest_psize


# -----------------------------------------------------------------------------
# 10.4 绘制主森林图
# -----------------------------------------------------------------------------

forest_height <- max(
  6.8,
  0.245 * forest_k + 2.2
)

png(
  filename = file.path(
    OUTPUT_DIR,
    "Glycemic_Conventional_Forest_Plot.png"
  ),
  width = 11.0,
  height = forest_height,
  units = "in",
  res = 600,
  bg = "white"
)

# 预留上方两层表头以及下方合并效应说明。
par(
  mar = c(4.0, 2.8, 1.3, 1.1),
  family = "sans"
)

metafor::forest(
  x = forest_plot_data$yi,
  vi = forest_plot_data$vi,

  slab = forest_plot_data$study_label,
  rows = forest_rows,

  # 左侧两组原始数据列：干预组 N/Mean/SD + 对照组 N/Mean/SD。
  ilab = cbind(
    forest_plot_data$int_samplesize,
    forest_plot_data$int_mean,
    forest_plot_data$int_sd,
    forest_plot_data$con_samplesize,
    forest_plot_data$con_mean,
    forest_plot_data$con_sd
  ),
  ilab.xpos = forest_ilab_xpos,
  ilab.pos = 2,
  # 不让 metafor 自动绘制 N / Mean / SD 表头。
  # 下面手动画两层表头，以保证 Intervention / Control 在上，N / Mean / SD 在下。
  ilab.lab = rep("", 6),

  xlim = forest_xlim,
  alim = forest_alim,
  textpos = c(forest_study_x, forest_annot_x),

  refline = 0,
  pch = 15,
  psize = forest_psize,
  col = "black",

  # 期刊森林图常见的浅蓝交替底纹。
  shade = "zebra",
  colshade = "#E8F1F8",

  annotate = TRUE,
  digits = 2,
  cex = ifelse(forest_k > 45, 0.55, ifelse(forest_k > 28, 0.63, 0.71)),

  xlab = "Standardized Mean Difference",
  header = FALSE,

  ylim = c(
    -2.8,
    forest_k + 2.35
  )
)


# -----------------------------------------------------------------------------
# 10.5 添加两层表头
#      第一层（上）：Intervention / Control
#      第二层（下）：N / Mean / SD
# -----------------------------------------------------------------------------

# 关键：把两层表头整体下移，紧贴第一条研究数据。
# 示例图中表头与第一行之间只有约 1 个行距，而不是原来的 3 个行距。
forest_group_header_y  <- forest_k + 1.65
forest_column_header_y <- forest_k + 1.08
forest_header_cex <- ifelse(forest_k > 45, 0.62, 0.70)
forest_study_header_x <- forest_study_x
forest_right_header_x <- forest_annot_x

# 上层总表头：Study / Intervention / Control / SMD [95% CI]
text(
  x = forest_study_header_x,
  y = forest_group_header_y,
  labels = "Study",
  font = 2,
  cex = forest_header_cex,
  pos = 4
)

text(
  x = mean(forest_ilab_xpos[1:3]),
  y = forest_group_header_y,
  labels = "Intervention",
  font = 2,
  cex = forest_header_cex
)

text(
  x = mean(forest_ilab_xpos[4:6]),
  y = forest_group_header_y,
  labels = "Control",
  font = 2,
  cex = forest_header_cex
)

text(
  x = forest_right_header_x,
  y = forest_group_header_y,
  labels = "SMD [95% CI]",
  font = 2,
  cex = forest_header_cex
)

# 下层列标题：N / Mean / SD + 森林图区标题
text(
  x = forest_ilab_xpos,
  y = rep(forest_column_header_y, 6),
  labels = c("N", "Mean", "SD", "N", "Mean", "SD"),
  font = 2,
  cex = forest_header_cex
)

text(
  x = mean(forest_alim),
  y = forest_column_header_y,
  labels = "Individual SMD (95% CI)",
  font = 2,
  cex = forest_header_cex
)

# 不再手动画第二条横线，避免与 metafor 默认分隔线重叠。



# -----------------------------------------------------------------------------
# 10.6 按 studyid 添加组间虚线分隔
# -----------------------------------------------------------------------------

forest_studyid_chr <- as.character(
  forest_plot_data$studyid
)

if (forest_k >= 2) {

  forest_boundaries <- which(
    forest_studyid_chr[-forest_k] !=
      forest_studyid_chr[-1]
  )

  if (length(forest_boundaries) > 0) {

    forest_separator_y <- forest_k - forest_boundaries + 0.5

    abline(
      h = forest_separator_y,
      lty = 3,
      lwd = 0.55,
      col = "grey65"
    )
  }
}


# -----------------------------------------------------------------------------
# 10.7 添加贝叶斯总体合并效应
# -----------------------------------------------------------------------------

metafor::addpoly(
  x = forest_pooled_median,
  ci.lb = forest_pooled_lower,
  ci.ub = forest_pooled_upper,
  row = -0.30,
  mlab = "Bayesian RE Model (95% CrI)",
  annotate = TRUE,
  digits = 2,
  col = "#1479B8",
  border = "#1479B8",
  cex = ifelse(forest_k > 45, 0.66, 0.76)
)

# 贝叶斯分析不使用频率学 p 值，因此这里报告获益方向的后验概率。
text(
  x = forest_xlim[1],
  y = -1.65,
  pos = 4,
  labels = paste0(
    "Posterior probability of benefit, Pr(Hedges' g < 0) = ",
    sprintf(
      "%.1f%%",
      100 * forest_prob_benefit
    )
  ),
  cex = ifelse(forest_k > 45, 0.62, 0.72)
)


dev.off()

cat(
  "\nConventional forest plot saved to:\n",
  file.path(
    OUTPUT_DIR,
    "Glycemic_Conventional_Forest_Plot.png"
  ),
  "\n"
)

# =============================================================================
# 11. 贝叶斯功效渐变漏斗图（Sports Medicine / BJSM 风格）
#    输出格式：仅 PNG
# =============================================================================

# 该图参考功效渐变漏斗图（Sunset funnel plot）的视觉结构进行绘制，
# 同时采用更简洁、更适合 Sports Medicine / BJSM 类期刊的版式。
#
# 图中信息如下：
#
# 1）横坐标：
#    每个效应量的观测 SMD（Hedges' g）yi。
#
# 2）纵坐标：
#    每个效应量的标准误 sei。
#    标准误越小，研究精确度越高，因此位于图形上方。
#    所以纵坐标采用反向刻度。
#
# 3）背景彩色条带：
#    表示在双侧 α = 0.05 条件下，假定真实效应等于当前贝叶斯总体
#    合并效应大小时，不同标准误对应的统计功效。
#
# 4）黑色漏斗边界：
#    使用围绕无效应值 0 构建的传统显著性边界：
#
#        x = 0 ± 1.96 × SE
#
# 5）黑色竖线：
#    表示无效应线 x = 0。
#
# 6）白色圆点：
#    表示每一个纳入的效应量。
#
# 重要说明：
#    该图属于视觉诊断工具，不应单独作为发表偏倚的统计学证据。
#    对小样本效应或潜在发表偏倚的判断应结合后续贝叶斯 Egger 型分析。


# -----------------------------------------------------------------------------
# 11.1 准备漏斗图数据
# -----------------------------------------------------------------------------

funnel_data <- my_data %>%
  mutate(
    # 为每个效应量创建唯一编号，便于后续识别。
    funnel_id = seq_len(n())
  )


# -----------------------------------------------------------------------------
# 11.2 设定用于功效计算的真实效应大小
# -----------------------------------------------------------------------------

# 功效计算需要设定一个“真实效应”。
# 这里采用贝叶斯三层 Meta 分析总体合并效应后验中位数的绝对值。
# 使用绝对值是因为统计功效取决于效应大小，而不取决于方向。
assumed_true_effect <- abs(
  pooled_median
)

# 如果总体合并效应极接近 0，则使用一个很小的正数避免数值异常。
if (!is.finite(assumed_true_effect) || assumed_true_effect < 1e-8) {
  assumed_true_effect <- 1e-8
}


# -----------------------------------------------------------------------------
# 11.3 构建标准误网格并计算功效
# -----------------------------------------------------------------------------

# 在 0 到最大标准误之间建立平滑网格。
funnel_se_grid <- seq(
  from = 0,
  to = max(
    funnel_data$sei,
    na.rm = TRUE
  ),
  length.out = 800
)

# 双侧 α = 0.05 对应的 Z 临界值。
z_alpha <- qnorm(
  0.975
)

# 对每一个标准误计算统计功效。
# 若真实效应为 delta，标准误为 se，则：
#   Z ~ N(delta / se, 1)
# 双侧检验拒绝域为：
#   |Z| > 1.96
# 因此统计功效为左右两个尾概率之和。
power_values <-
  pnorm(
    -z_alpha,
    mean = assumed_true_effect / funnel_se_grid,
    sd = 1
  ) +
  (
    1 -
      pnorm(
        z_alpha,
        mean = assumed_true_effect / funnel_se_grid,
        sd = 1
      )
  )

# 当标准误为 0 时，理论功效趋近于 100%。
power_values[1] <- 1

funnel_power <- data.frame(
  sei = funnel_se_grid,
  power = power_values * 100
)


# -----------------------------------------------------------------------------
# 11.4 划分功效区间
# -----------------------------------------------------------------------------

# 将功效划分为 10 个等级。
power_breaks <- seq(
  0,
  100,
  by = 10
)

power_labels <- c(
  'Power 0 - 10',
  'Power 10 - 20',
  'Power 20 - 30',
  'Power 30 - 40',
  'Power 40 - 50',
  'Power 50 - 60',
  'Power 60 - 70',
  'Power 70 - 80',
  'Power 80 - 90',
  'Power 90 - 100'
)

funnel_power$power_band <- cut(
  funnel_power$power,
  breaks = power_breaks,
  labels = power_labels,
  include.lowest = TRUE,
  right = TRUE
)

# 根据功效区间变化识别连续色带。
band_change <- c(
  TRUE,
  funnel_power$power_band[-1] !=
    funnel_power$power_band[-nrow(funnel_power)]
)

funnel_power$band_id <- cumsum(
  band_change
)

# 汇总每个功效色带对应的标准误范围。
power_rects <- funnel_power %>%
  group_by(
    band_id,
    power_band
  ) %>%
  summarise(
    ymin = min(
      sei
    ),
    ymax = max(
      sei
    ),
    .groups = 'drop'
  )


# -----------------------------------------------------------------------------
# 11.5 构建漏斗边界
# -----------------------------------------------------------------------------

# 传统漏斗边界围绕无效应值 0 构建。
funnel_limits <- data.frame(
  sei = funnel_se_grid
) %>%
  mutate(
    lower_limit = -1.96 * sei,
    upper_limit =  1.96 * sei
  )


# -----------------------------------------------------------------------------
# 11.6 自动确定横坐标范围
# -----------------------------------------------------------------------------

# 取所有观测效应量和漏斗边界的最大绝对值，
# 以 0 为中心建立对称横坐标，使图形更接近标准漏斗图。
abs_x <- max(
  abs(
    c(
      funnel_data$yi,
      funnel_limits$lower_limit,
      funnel_limits$upper_limit
    )
  ),
  na.rm = TRUE
)

if (!is.finite(abs_x) || abs_x <= 0) {
  abs_x <- 10
}

# 左右对称，并额外增加少量留白。
funnel_x_min <- -1.08 * abs_x
funnel_x_max <-  1.08 * abs_x

# 右侧功效百分比标签的位置。
power_label_x <- funnel_x_max + 0.055 * abs_x


# -----------------------------------------------------------------------------
# 11.7 定义功效色板
# -----------------------------------------------------------------------------

# 颜色由低功效的红色逐渐过渡到高功效的绿色，
# 接近示例图，同时保持期刊图的克制感。
power_palette <- c(
  'Power 0 - 10'   = '#D73027',
  'Power 10 - 20'  = '#E95A3A',
  'Power 20 - 30'  = '#F46D43',
  'Power 30 - 40'  = '#FDAE61',
  'Power 40 - 50'  = '#F6D77A',
  'Power 50 - 60'  = '#F4ECB0',
  'Power 60 - 70'  = '#D6E98B',
  'Power 70 - 80'  = '#A6D96A',
  'Power 80 - 90'  = '#66BD63',
  'Power 90 - 100' = '#1A9850'
)


# -----------------------------------------------------------------------------
# 11.8 准备右侧功效百分比标签
# -----------------------------------------------------------------------------

power_rects <- power_rects %>%
  mutate(
    y_mid = (ymin + ymax) / 2
  )

power_right_labels <- c(
  '5%',
  '15%',
  '25%',
  '35%',
  '45%',
  '55%',
  '65%',
  '75%',
  '85%',
  '95%'
)

power_rects$power_text <- power_right_labels[
  match(
    power_rects$power_band,
    power_labels
  )
]

# 为避免高功效区域标签过度拥挤，仅保留重点标签。
power_rects_label <- power_rects %>%
  filter(
    power_text %in% c(
      '95%',
      '75%',
      '55%',
      '35%',
      '15%',
      '5%'
    )
  )


# -----------------------------------------------------------------------------
# 11.9 绘制 Sports Medicine / BJSM 风格功效渐变漏斗图
# -----------------------------------------------------------------------------

p_funnel <- ggplot() +

  # 背景功效色带
  geom_rect(
    data = power_rects,
    aes(
      xmin = funnel_x_min,
      xmax = funnel_x_max,
      ymin = ymin,
      ymax = ymax,
      fill = power_band
    ),
    colour = 'white',
    linewidth = 0.20,
    alpha = 0.97
  ) +

  # 左侧漏斗边界
  geom_line(
    data = funnel_limits,
    aes(
      x = lower_limit,
      y = sei
    ),
    linewidth = 0.80,
    colour = 'black'
  ) +

  # 右侧漏斗边界
  geom_line(
    data = funnel_limits,
    aes(
      x = upper_limit,
      y = sei
    ),
    linewidth = 0.80,
    colour = 'black'
  ) +

  # 中间无效应线
  geom_vline(
    xintercept = 0,
    linewidth = 0.80,
    colour = 'black'
  ) +

  # 纳入效应量
  geom_point(
    data = funnel_data,
    aes(
      x = yi,
      y = sei
    ),
    shape = 21,
    size = 1.85,
    stroke = 0.35,
    fill = 'white',
    colour = 'black',
    alpha = 0.96
  ) +

  # 右侧功效百分比标签
  geom_text(
    data = power_rects_label,
    aes(
      x = power_label_x,
      y = y_mid,
      label = power_text
    ),
    hjust = 0,
    size = 2.8,
    colour = 'grey30'
  ) +

  # 图题与坐标轴
  labs(
    title = 'Bayesian power-enhanced funnel plot',
    subtitle = paste0(
      'Assumed true effect = ',
      sprintf(
        '%.2f',
        assumed_true_effect
      ),
      " (Hedges' g)"
    ),
    x = 'Effect',
    y = 'Standard Error',
    fill = NULL
  ) +

  # 功效配色
  scale_fill_manual(
    values = power_palette,
    drop = FALSE
  ) +

  # 纵坐标反向
  scale_y_reverse(
    expand = expansion(
      mult = c(
        0.01,
        0.025
      )
    )
  ) +

  # 横坐标范围，并为右侧功效标签预留空间
  coord_cartesian(
    xlim = c(
      funnel_x_min,
      funnel_x_max + 0.16 * abs_x
    ),
    clip = 'off'
  ) +

  # Sports Medicine / BJSM 风格主题
  theme_classic(
    base_size = 10
  ) +

  theme(
    plot.title = element_text(
      size = 11.5,
      face = 'bold',
      hjust = 0.5,
      colour = 'black'
    ),

    plot.subtitle = element_text(
      size = 9.5,
      hjust = 0.5,
      colour = 'black',
      margin = margin(
        b = 5
      )
    ),

    axis.title.x = element_text(
      size = 9.5,
      colour = 'black',
      margin = margin(
        t = 6
      )
    ),

    axis.title.y = element_text(
      size = 9.5,
      colour = 'black',
      margin = margin(
        r = 6
      )
    ),

    axis.text = element_text(
      size = 8.5,
      colour = 'black'
    ),

    axis.line = element_line(
      linewidth = 0.45,
      colour = 'black'
    ),

    axis.ticks = element_line(
      linewidth = 0.35,
      colour = 'black'
    ),

    legend.position = 'bottom',
    legend.direction = 'horizontal',
    legend.box = 'horizontal',

    legend.text = element_text(
      size = 7.2,
      colour = 'black'
    ),

    legend.key.width = grid::unit(
      0.72,
      'cm'
    ),

    legend.key.height = grid::unit(
      0.28,
      'cm'
    ),

    panel.background = element_rect(
      fill = 'white',
      colour = NA
    ),

    plot.background = element_rect(
      fill = 'white',
      colour = NA
    ),

    plot.margin = margin(
      t = 5,
      r = 36,
      b = 5,
      l = 5
    )
  ) +

  guides(
    fill = guide_legend(
      nrow = 2,
      byrow = TRUE
    )
  )


# -----------------------------------------------------------------------------
# 11.10 保存漏斗图
# -----------------------------------------------------------------------------

# 仅输出高分辨率 PNG。
ggsave(
  filename = file.path(
    OUTPUT_DIR,
    'Glycemic_Bayesian_Power_Enhanced_Funnel_Plot_BJSM.png'
  ),
  plot = p_funnel,
  device = 'png',
  width = 7.2,
  height = 5.8,
  units = 'in',
  dpi = 600,
  bg = 'white'
)

cat(
  '
Sports Medicine / BJSM 风格功效渐变漏斗图已保存至：
',
  file.path(
    OUTPUT_DIR,
    'Glycemic_Bayesian_Power_Enhanced_Funnel_Plot_BJSM.png'
  ),
  '
'
)


# =============================================================================
# 12. 贝叶斯 Egger 型小样本效应分析
# =============================================================================



# 该分析为贝叶斯 Meta 回归，将中心化后的标准误作为
# 调节变量。对标准误进行中心化可以使截距更易解释，
# 同时通常有助于提高数值稳定性。
#
# 系数 b_sei_c 用于量化研究精确度与
# 观测效应量之间的关系。解释时应结合该系数的后验分布、
# 95% CrI 以及相应后验概率综合判断。

my_data <- my_data %>%
  mutate(
    sei_c = sei - mean(
      sei,
      na.rm = TRUE
    )
  )


egger.model <- safe_brm(
  formula =
    yi ~
      1 +
      sei_c +
      (1 | studyid) +
      (1 | effectid) +
      fcor(V),

  data = my_data,
  data2 = list(V = V),

  family = gaussian(),

  prior = c(
    prior(
      normal(0, 10),
      class = "Intercept"
    ),
    prior(
      normal(0, 5),
      class = "b"
    ),
    prior(
      student_t(3, 0, 5),
      class = "sd"
    ),
    prior(constant(1), class = "sigma")
  ),

  chains = 4,
  iter = 6000,
  warmup = 3000,
  cores = 4,

  seed = SEED,

  control = list(
    adapt_delta = 0.99,
    max_treedepth = 15
  ),

  save_pars = save_pars(
    all = TRUE
  ),

  refresh = 500
)


cat("\n============================================================\n")
cat("Bayesian Egger-type model\n")
cat("============================================================\n")
print(
  summary(
    egger.model
  )
)


# -----------------------------------------------------------------------------
# 11.1 汇总标准误调节变量的后验结果
# -----------------------------------------------------------------------------

egger_draws <- posterior::as_draws_df(
  egger.model
)

egger_beta <- egger_draws$b_sei_c

egger_result <- data.frame(
  Median = median(
    egger_beta
  ),

  Lower_95CrI = unname(
    quantile(
      egger_beta,
      0.025
    )
  ),

  Upper_95CrI = unname(
    quantile(
      egger_beta,
      0.975
    )
  ),

  Pr_beta_greater_0 = mean(
    egger_beta > 0
  ),

  Pr_beta_less_0 = mean(
    egger_beta < 0
  )
)

cat("\n============================================================\n")
cat("Bayesian Egger-type result\n")
cat("============================================================\n")
print(
  egger_result
)


# =============================================================================
# 13. 使用 LOO 与 Pareto-k 进行贝叶斯影响诊断
# =============================================================================

# 留一法交叉验证可为每个观测值提供 Pareto-k 诊断指标。
# 较大的 Pareto-k 表明相应观测值较难通过重要性抽样进行
# 可靠近似，因此可能具有较高影响性。
#
# 常用的实际解释标准：
#   k <= 0.5       : generally good
#   0.5 < k <= 0.7 : usually acceptable
#   k > 0.7        : potentially influential / requires attention
#
# 本代码预先将 k > 0.7 设为进入敏感性分析的判定阈值。

# V 非对角时联合似然不可分解为独立观测的似然乘积。
# 使用多元正态条件密度 log p(y_i | y_-i, theta) 进行逐效应量 PSIS-LOO，
# 保持原有逐行 Pareto-k 诊断与后续敏感性分析的对应关系。
mu_draws <- brms::posterior_linpred(full.model, transform = FALSE)
Q_sampling <- chol2inv(chol(V))
residual_draws <- -sweep(mu_draws, 2, my_data$yi, FUN = "-")
precision_residual <- residual_draws %*% Q_sampling
log_lik_cond <- -0.5 * log(2 * pi) +
  matrix(log(diag(Q_sampling)) / 2, nrow = nrow(mu_draws),
         ncol = ncol(mu_draws), byrow = TRUE) -
  0.5 * sweep(precision_residual^2, 2, diag(Q_sampling), FUN = "/")

# 按列平移对数似然后计算相对有效样本量，避免 exp() 下溢。
chain_id <- posterior::as_draws_df(full.model)$.chain
stopifnot(length(chain_id) == nrow(log_lik_cond),
          ncol(log_lik_cond) == nrow(my_data))
lik_scaled <- exp(sweep(log_lik_cond, 2, apply(log_lik_cond, 2, max), FUN = "-"))
r_eff_cond <- loo::relative_eff(lik_scaled, chain_id = chain_id)
loo_result <- loo::loo(log_lik_cond, r_eff = r_eff_cond)

cat("\n============================================================\n")
cat("LOO diagnostics\n")
cat("============================================================\n")
print(
  loo_result
)


# 提取每个效应量对应的 Pareto-k 值。
pareto_k <- loo::pareto_k_values(
  loo_result
)

# 将 Pareto-k 值加入分析数据集。
my_data$Pareto_k <- pareto_k


cat("\n============================================================\n")
cat("Pareto-k by effect size\n")
cat("============================================================\n")
print(
  my_data[
    ,
    c(
      "studyid",
      "effectid",
      "author",
      "yi",
      "Pareto_k"
    )
  ]
)


# =============================================================================
# 14. 识别潜在高影响观测值
# =============================================================================

PARETO_K_THRESHOLD <- 0.7

potential_influential <- which(
  pareto_k > PARETO_K_THRESHOLD
)

cat(
  "\nNumber of observations with Pareto-k > ",
  PARETO_K_THRESHOLD,
  ": ",
  length(potential_influential),
  "\n",
  sep = ""
)


if (length(potential_influential) > 0) {

  influential_data <- my_data[
    potential_influential,
    c(
      "studyid",
      "effectid",
      "author",
      "yi",
      "vi",
      "sei",
      "Pareto_k"
    )
  ]

  cat("\nPotentially influential observations:\n")
  print(
    influential_data
  )

} else {

  cat(
    "\nNo observations with Pareto-k > ",
    PARETO_K_THRESHOLD,
    " were identified.\n",
    sep = ""
  )
}


# =============================================================================
# 15. 敏感性分析
# =============================================================================

# 如果识别出潜在高影响观测值，则删除这些数据行，并
# 重新拟合与主分析完全相同的贝叶斯三层模型。
#
# 应将敏感性分析结果与主分析的总体合并结果进行比较，以判断
# 删除高影响观测值后总体合并结论是否发生实质性变化。

if (length(potential_influential) > 0) {

  # 删除被 Pareto-k 标记为潜在高影响的数据行。
  sensitivity_data <- my_data[
    -potential_influential,
    ,
    drop = FALSE
  ]

  # 删除未被使用的因子水平。
  sensitivity_data <- droplevels(
    sensitivity_data
  )

  sensitivity_V <- V[-potential_influential, -potential_influential, drop = FALSE]


  # ---------------------------------------------------------------------------
  # 15.1 重新拟合相同的贝叶斯三层模型
  # ---------------------------------------------------------------------------

  sensitivity.model <- safe_brm(
    formula =
      yi ~
        1 +
        (1 | studyid) +
        (1 | effectid) +
        fcor(V),

    data = sensitivity_data,
    data2 = list(V = sensitivity_V),

    family = gaussian(),

    prior = priors,

    chains = 4,
    iter = 6000,
    warmup = 3000,
    cores = 4,

    seed = SEED,

    control = list(
      adapt_delta = 0.99,
      max_treedepth = 15
    ),

    save_pars = save_pars(
      all = TRUE
    ),

    refresh = 500
  )


  cat("\n============================================================\n")
  cat("Sensitivity model\n")
  cat("============================================================\n")
  print(
    summary(
      sensitivity.model
    )
  )


  # ---------------------------------------------------------------------------
  # 15.2 汇总敏感性分析的总体合并效应
  # ---------------------------------------------------------------------------

  sensitivity_draws <- posterior::as_draws_df(
    sensitivity.model
  )

  sensitivity_result <- data.frame(
    Mean = mean(
      sensitivity_draws$b_Intercept
    ),

    Median = median(
      sensitivity_draws$b_Intercept
    ),

    Lower_95CrI = unname(
      quantile(
        sensitivity_draws$b_Intercept,
        0.025
      )
    ),

    Upper_95CrI = unname(
      quantile(
        sensitivity_draws$b_Intercept,
        0.975
      )
    ),

    Pr_Hedges_g_less_than_0 = mean(
      sensitivity_draws$b_Intercept < 0
    ),

    Pr_Hedges_g_greater_than_0 = mean(
      sensitivity_draws$b_Intercept > 0
    )
  )


  cat("\n============================================================\n")
  cat("Sensitivity pooled effect\n")
  cat("============================================================\n")
  print(
    sensitivity_result
  )

} else {

  cat(
    "\nSensitivity refit was not performed because no observation had Pareto-k > ",
    PARETO_K_THRESHOLD,
    ".\n",
    sep = ""
  )
}


# =============================================================================
# 说明：已按要求删除“逐研究删除（leave-one-study-out）贝叶斯敏感性分析”
# 及其对应森林图。前面的 PSIS-LOO / Pareto-k 诊断保留，因为它属于
# 贝叶斯模型影响诊断，而不是逐研究删除重拟合。
# =============================================================================


# =============================================================================
# 16. 分析结束
# =============================================================================

cat("\n============================================================\n")
cat("Analysis completed.\n")
cat("All figures were exported as PNG files only.\n")
cat("Figure output directory:", OUTPUT_DIR, "\n")
cat("============================================================\n")

# ============================================================
# 2. Bayesian model with reference group
# ============================================================

priors_ref <- c(
  
  # 参考组的总体效应
  prior(
    normal(0, 5),
    class = "Intercept"
  ),
  
  # 其他组相对于参考组的差异
  prior(
    normal(0, 5),
    class = "b"
  ),
  
  # study-level heterogeneity
  prior(
    student_t(3, 0, 2.5),
    class = "sd"
  )
)

# 保持该亚组模型原有固定效应及随机效应结构；仅使 V 与有效数据行对应。
Exercise_type_Period_coded_data <- droplevels(my_data[!is.na(my_data$Exercise_type_Period_coded), , drop = FALSE])
Exercise_type_Period_coded_V <- build_sampling_V(Exercise_type_Period_coded_data)

Exercise_type_Period_coded_bayes <- safe_brm(
  
  yi ~
    factor(Exercise_type_Period_coded) +
    (1 | studyid) + fcor(V),
  
  data = Exercise_type_Period_coded_data,
  data2 = list(V = Exercise_type_Period_coded_V),
  
  family = gaussian(),
  
  prior = c(priors_ref, prior(constant(1), class = "sigma")),
  
  chains = 4,
  cores = 4,
  iter = 6000,
  warmup = 3000,
  
  seed = 1234,
  
  control = list(
    adapt_delta = 0.95,
    max_treedepth = 12
  )
)

summary(Exercise_type_Period_coded_bayes)

# ============================================================
# 3. Bayesian model WITHOUT intercept
# Each coefficient = pooled effect of one subgroup
# ============================================================

priors_group <- c(
  
  # 每个亚组效应
  prior(
    normal(0, 5),
    class = "b"
  ),
  
  # study-level heterogeneity
  prior(
    student_t(3, 0, 2.5),
    class = "sd"
  )
)

Exercise_type_Period_coded2_bayes <- safe_brm(
  
  yi ~
    0 + factor(Exercise_type_Period_coded) +
    (1 | studyid) + fcor(V),
  
  data = Exercise_type_Period_coded_data,
  data2 = list(V = Exercise_type_Period_coded_V),
  
  family = gaussian(),
  
  prior = c(priors_group, prior(constant(1), class = "sigma")),
  
  chains = 4,
  cores = 4,
  iter = 6000,
  warmup = 3000,
  
  seed = 1234,
  
  control = list(
    adapt_delta = 0.95,
    max_treedepth = 12
  )
)

summary(Exercise_type_Period_coded2_bayes)

# ============================================================
# 2. Bayesian model with reference group
# ============================================================

priors_ref <- c(
  
  # 参考组的总体效应
  prior(
    normal(0, 5),
    class = "Intercept"
  ),
  
  # 其他组相对于参考组的差异
  prior(
    normal(0, 5),
    class = "b"
  ),
  
  # study-level heterogeneity
  prior(
    student_t(3, 0, 2.5),
    class = "sd"
  )
)

# 保持该亚组模型原有固定效应及随机效应结构；仅使 V 与有效数据行对应。
Period_coded_data <- droplevels(my_data[!is.na(my_data$Period_coded), , drop = FALSE])
Period_coded_V <- build_sampling_V(Period_coded_data)

Period_coded_bayes <- safe_brm(
  
  yi ~
    factor(Period_coded) +
    (1 | studyid) + fcor(V),
  
  data = Period_coded_data,
  data2 = list(V = Period_coded_V),
  
  family = gaussian(),
  
  prior = c(priors_ref, prior(constant(1), class = "sigma")),
  
  chains = 4,
  cores = 4,
  iter = 6000,
  warmup = 3000,
  
  seed = 1234,
  
  control = list(
    adapt_delta = 0.95,
    max_treedepth = 12
  )
)

summary(Period_coded_bayes)

# ============================================================
# 3. Bayesian model WITHOUT intercept
# Each coefficient = pooled effect of one subgroup
# ============================================================

priors_group <- c(
  
  # 每个亚组效应
  prior(
    normal(0, 5),
    class = "b"
  ),
  
  # study-level heterogeneity
  prior(
    student_t(3, 0, 2.5),
    class = "sd"
  )
)

Period_coded2_bayes <- safe_brm(
  
  yi ~
    0 + factor(Period_coded) +
    (1 | studyid) + fcor(V),
  
  data = Period_coded_data,
  data2 = list(V = Period_coded_V),
  
  family = gaussian(),
  
  prior = c(priors_group, prior(constant(1), class = "sigma")),
  
  chains = 4,
  cores = 4,
  iter = 6000,
  warmup = 3000,
  
  seed = 1234,
  
  control = list(
    adapt_delta = 0.95,
    max_treedepth = 12
  )
)

summary(Period_coded2_bayes)

