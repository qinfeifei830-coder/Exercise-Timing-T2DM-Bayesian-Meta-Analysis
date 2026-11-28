# =============================================================================
# Bayesian three-level subgroup meta-analysis | Reference-style A-D figure
# 基于上传脚本修改：统计模型、先验、后验抽样、排序概率的计算保留原逻辑。
# A = 两两后验优效概率；B = P(best)；C = 排名概率；D = 后验密度与阈值概率。
# 注意：本脚本仍然分析 Hedges' g，不是参考图片中的血压 MD (mmHg)。
# This is subgroup posterior ranking, NOT a network meta-analysis or SUCRA.
# =============================================================================

# =============================================================================
# 0. 主要设置：首先核对下面的文件名和工作表名
# =============================================================================
DATA_FILE  <- "Acute.xlsx"  # 也可使用 "C:/Users/你的用户名/Desktop/Chronic.xlsx"
DATA_SHEET <- "Glycemic Variability, Peaks"
# 其他可选工作表：
# "Basal and Overall Glycemic Cont"
# "Glycemic Exposure and Postprand"

RUN_MODE <- "full"
# "full"        = 读取 Excel，拟合原模型，计算结果，再生成四联图。
# "saved_model" = 读取原脚本已保存的 Bayesian_Model.rds，仅重新计算后验汇总并绘图。
#                不重新运行 MCMC。只改字体时，优先使用此模式。

BETTER_DIRECTION  <- "lower"
HEDGES_G_THRESHOLD <- -0.2
# 保留原来的方向约定；若包含 TIR 等“越高越好”的结局，须在输入数据中
# 事先统一效应方向。本次排版修改不自动翻转数据，也不修改效应量。
# -0.2 为预设标准化效应阈值，不是所有结局通用的个体水平 MCID。

SEED <- 1234
AUTO_INSTALL_PACKAGES <- TRUE  # 仅安装缺少的包；需要可用的 CRAN 网络连接
SAVE_SINGLE_PANELS    <- TRUE  # 同时保留 A、B、C、D 单图
SAVE_TIFF             <- FALSE # 需要 TIFF 时改为 TRUE；默认输出 PNG + PDF
SAVE_PREVIEW          <- TRUE  # 另存 150 dpi 预览，正式 PNG 为 600 dpi
PRINT_TO_PLOTS_PANE   <- TRUE  # 也在 Plots 窗口显示；字号/版式以导出的文件为准

OUTCOME_FULL_NAME <- DATA_SHEET
OUTCOME_NAME <- gsub("[^A-Za-z0-9]+", "_", as.character(DATA_SHEET))
OUTCOME_NAME <- gsub("^_|_$", "", OUTCOME_NAME)

# 保留原来的目录及模型文件命名，便于直接读取你已经跑过的模型。
OUTPUT_DIR <- paste0(OUTCOME_NAME, "_Exercise_Timing_Bayesian_Ranking")
MODEL_FILE <- file.path(
  OUTPUT_DIR, paste0(OUTCOME_NAME, "_Exercise_Timing_Bayesian_Model.rds")
)
# saved_model 模式也可直接将 MODEL_FILE 改为已有 .rds 文件的完整路径。
# 急性/慢性使用同名工作表时，建议在各自独立的工作目录中运行，避免覆盖。

FIGURE_DIR <- file.path(OUTPUT_DIR, "Figure_ABCD")
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

if (!RUN_MODE %in% c("full", "saved_model")) {
  stop('RUN_MODE must be "full" or "saved_model".', call. = FALSE)
}
if (!BETTER_DIRECTION %in% c("lower", "higher")) {
  stop('BETTER_DIRECTION must be "lower" or "higher".', call. = FALSE)
}
if (length(HEDGES_G_THRESHOLD) != 1L || !is.finite(HEDGES_G_THRESHOLD)) {
  stop("HEDGES_G_THRESHOLD must be a single finite number.", call. = FALSE)
}
if (BETTER_DIRECTION == "lower" && HEDGES_G_THRESHOLD >= 0) {
  stop("A lower-is-better threshold must be negative in this script.", call. = FALSE)
}

# =============================================================================
# 0.1 字体与画布：集中设置，不再将四张小 PNG 缩小后拼接
# =============================================================================
REQUESTED_FONT <- "Arial Narrow"  # 优先选用接近参考图的窄体无衬线字体
FONT_SCALE <- 1.00                # 仍觉字号小，可改成 1.10（整体放大 10%）

FONT_PT <- c(
  panel             = 26.0,      # A / B / C / D
  group             = 13.0,      # 分组名称：统一黑色加粗
  axis_title        = 14.0,
  axis_tick         = 12.0,
  heat_x            = 10.5,      # A 图倾斜的横轴标签
  heat_number       = 11.0,      # A/C 图格内百分比
  bar_number        = 12.5,      # B 图条形末端百分比
  ridge_probability = 11.5,      # D 图右侧 P(g < -0.2)
  legend_title      = 11.5,
  legend_text       = 10.5,
  caption           = 10.5
) * FONT_SCALE

FIG_WIDTH_IN  <- 12.6
FIG_HEIGHT_IN <- 11.4
EXPORT_DPI    <- 600
AUTO_EXPAND_FOR_MANY_GROUPS <- TRUE
# 以上画布比例接近参考图；>9 组时增大画布，而不是自动缩小字号。
LABEL_MAX_WIDTH_PT <- 135 * FONT_SCALE
RIDGE_SCALE <- 1.00
SHADE_THRESHOLD_REGION <- FALSE  # 参考图为白底；原先淡绿色阈值区可在此恢复

# 所有 FONT_PT 都以 pt 为单位。geom_text 的默认单位为 mm，统一转换。
pt_to_mm <- function(x) as.numeric(x) / (72.27 / 25.4)
# API reference: https://ggplot2.tidyverse.org/reference/geom_text.html

# =============================================================================
# 0.2 Packages
# =============================================================================
needed_packages <- c(
  "brms", "posterior", "dplyr", "tidyr", "ggplot2", "scales", "viridisLite",
  "ggridges", "cowplot", "ragg", "systemfonts"
)
if (RUN_MODE == "full") {
  needed_packages <- c("readxl", "metafor", needed_packages)
}

missing_packages <- needed_packages[
  !vapply(needed_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) && AUTO_INSTALL_PACKAGES) {
  message("Installing missing packages: ", paste(missing_packages, collapse = ", "))
  tryCatch(
    utils::install.packages(missing_packages, repos = "https://cloud.r-project.org"),
    error = function(e) message("Package installation failed: ", conditionMessage(e))
  )
}
missing_packages <- needed_packages[
  !vapply(needed_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Missing R packages: ", paste(missing_packages, collapse = ", "),
    ". Install them and run the script again.", call. = FALSE
  )
}
if (utils::packageVersion("ggplot2") < "3.4.0") {
  stop("Please update ggplot2 to version 3.4.0 or later.", call. = FALSE)
}
if (utils::packageVersion("ggridges") < "0.5.6") {
  stop("Please update ggridges to version 0.5.6 or later.", call. = FALSE)
}

suppressPackageStartupMessages({
  library(brms)
  library(posterior)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
  library(ggridges)
  if (RUN_MODE == "full") {
    library(readxl)
    library(metafor)
  }
})

# 自动检查字体。没有 Arial Narrow 时不报错，回退到可用字体。
# 不安装、打包或分发字体文件。
choose_font <- function(requested) {
  available <- unique(systemfonts::system_fonts()$family)
  candidates <- unique(c(
    requested, "Arial", "Liberation Sans Narrow", "Nimbus Sans Narrow",
    "Liberation Sans", "DejaVu Sans"
  ))
  at <- match(tolower(candidates), tolower(available))
  at <- at[!is.na(at)]
  if (length(at)) available[at[1L]] else "sans"
}
PLOT_FONT_FAMILY <- choose_font(REQUESTED_FONT)
message("Figure font: ", PLOT_FONT_FAMILY)
if (!identical(tolower(PLOT_FONT_FAMILY), tolower(REQUESTED_FONT))) {
  message("Requested font was not found; a locally available fallback is being used.")
}

# cowplot 的临时绘图设备同样使用 ragg，避免 Arial 字体在中间步骤丢失。
cowplot::set_null_device("agg")
# API references:
# https://wilkelab.org/cowplot/reference/set_null_device.html
# https://ragg.r-lib.org/reference/agg_png.html

# 本脚本使用系统字体 + ragg，不依赖 showtext。
# 因此这里不调用任何 showtext 函数，避免未安装该包时出现依赖提示。

# 兼容原代码中 posterior predictive check 的字体变量。
FONT_TITLE        <- 17 * FONT_SCALE
FONT_SUBTITLE     <- 13 * FONT_SCALE
FONT_AXIS_TITLE   <- unname(FONT_PT["axis_title"])
FONT_AXIS_TEXT    <- unname(FONT_PT["axis_tick"])
FONT_LEGEND_TITLE <- unname(FONT_PT["legend_title"])
FONT_LEGEND_TEXT  <- unname(FONT_PT["legend_text"])
FONT_CAPTION      <- unname(FONT_PT["caption"])

N_CORES <- parallel::detectCores()
if (is.na(N_CORES)) N_CORES <- 1L
N_CORES <- max(1L, min(4L, as.integer(N_CORES)))
options(mc.cores = N_CORES)
set.seed(SEED)

# =============================================================================
# 1-9. 原数据处理与模型拟合，或读取已有模型
# =============================================================================
if (RUN_MODE == "full") {
  if (!file.exists(DATA_FILE)) {
    stop(
      "Excel file not found: ", DATA_FILE,
      "\nSet DATA_FILE to the full path, or set the working directory to its folder.",
      call. = FALSE
    )
  }
  available_sheets <- readxl::excel_sheets(DATA_FILE)
  if (!DATA_SHEET %in% available_sheets) {
    stop(
      "Worksheet not found: ", DATA_SHEET,
      "\nAvailable sheets: ", paste(available_sheets, collapse = " | "), call. = FALSE
    )
  }

  # =============================================================================
  # 1. Read data
  # =============================================================================

  raw_data <- read_excel(
    path = DATA_FILE,
    sheet = DATA_SHEET
  )


  # -----------------------------------------------------------------------------
  # 1.1 Check required variables and automatically detect the exercise group column
  # -----------------------------------------------------------------------------
  #
  # Acute(5).xlsx is not fully consistent across sheets:
  # - Sheet 1 uses: Exercise_time_Method + Exercise_time_Method_coded
  # - Sheets 2/3 use: Exercise time  Method and have NO coded column
  #
  # Therefore the script now:
  # 1) checks only the genuinely required meta-analysis columns;
  # 2) automatically detects the exercise timing/method text column;
  # 3) uses an existing coded column when available;
  # 4) otherwise generates a stable numeric code automatically.
  # -----------------------------------------------------------------------------

  required_columns <- c(
    "studyid",
    "effectid",
    "author",
    "int_samplesize",
    "int_mean",
    "int_sd",
    "con_samplesize",
    "con_mean",
    "con_sd"
  )

  missing_columns <- setdiff(
    required_columns,
    names(raw_data)
  )

  if (length(missing_columns) > 0) {
    stop(
      paste0(
        "Missing required columns: ",
        paste(
          missing_columns,
          collapse = ", "
        )
      )
    )
  }


  # Candidate text-column names occurring in your current/older files
  method_candidates <- c(
    "Exercise_time_Method",
    "Exercise time  Method",
    "Exercise time Method",
    "Exercise_type_Period"
  )

  method_col <- method_candidates[
    method_candidates %in% names(raw_data)
  ][1]

  if (length(method_col) == 0 || is.na(method_col)) {
    stop(
      paste0(
        "Could not find an exercise timing/method column. Available columns are: ",
        paste(names(raw_data), collapse = ", ")
      )
    )
  }

  cat("\nDetected exercise grouping column: ", method_col, "\n", sep = "")


  # Candidate coded-column names
  coded_candidates <- c(
    "Exercise_time_Method_coded",
    "Exercise time Method coded",
    "Exercise_type_Period_coded"
  )

  coded_col <- coded_candidates[
    coded_candidates %in% names(raw_data)
  ][1]


  # Standardise the grouping variables used by the rest of this script.
  raw_data <- raw_data %>%
    mutate(
      Exercise_group_raw = trimws(
        as.character(.data[[method_col]])
      )
    )

  # Treat blank strings as missing
  raw_data$Exercise_group_raw[
    raw_data$Exercise_group_raw == ""
  ] <- NA_character_


  if (length(coded_col) > 0 && !is.na(coded_col)) {

    cat("Detected coded grouping column: ", coded_col, "\n", sep = "")

    raw_data <- raw_data %>%
      mutate(
        Exercise_group_coded = suppressWarnings(
          as.numeric(
            as.character(.data[[coded_col]])
          )
        )
      )

    # If an existing coded value is missing/non-numeric, fall back to automatic coding
    if (any(is.na(raw_data$Exercise_group_coded) & !is.na(raw_data$Exercise_group_raw))) {
      warning(
        "Some existing exercise group codes were missing/non-numeric; ",
        "codes were regenerated automatically from the text labels."
      )

      ordered_groups <- unique(
        raw_data$Exercise_group_raw[
          !is.na(raw_data$Exercise_group_raw)
        ]
      )

      raw_data$Exercise_group_coded <- match(
        raw_data$Exercise_group_raw,
        ordered_groups
      )
    }

  } else {

    cat(
      "No coded grouping column found; generating codes automatically from exercise labels.\n"
    )

    # Preserve order of first appearance in the Excel sheet
    ordered_groups <- unique(
      raw_data$Exercise_group_raw[
        !is.na(raw_data$Exercise_group_raw)
      ]
    )

    raw_data$Exercise_group_coded <- match(
      raw_data$Exercise_group_raw,
      ordered_groups
    )
  }


  # Verify one code corresponds to only one exercise label
  code_label_check <- raw_data %>%
    filter(
      !is.na(Exercise_group_raw),
      !is.na(Exercise_group_coded)
    ) %>%
    distinct(
      Exercise_group_coded,
      Exercise_group_raw
    )

  duplicated_code <- code_label_check %>%
    count(Exercise_group_coded) %>%
    filter(n > 1)

  if (nrow(duplicated_code) > 0) {
    warning(
      "Existing coded values were not uniquely mapped to exercise labels; ",
      "codes are being regenerated automatically."
    )

    ordered_groups <- unique(
      raw_data$Exercise_group_raw[
        !is.na(raw_data$Exercise_group_raw)
      ]
    )

    raw_data$Exercise_group_coded <- match(
      raw_data$Exercise_group_raw,
      ordered_groups
    )
  }


  # =============================================================================
  # 2. Calculate effect sizes: Hedges' g
  # =============================================================================
  #
  # metafor::escalc(measure = "SMD") returns the bias-corrected
  # standardized mean difference (Hedges' g).
  #
  # int_mean = intervention group mean
  # con_mean = control/comparator group mean
  # Therefore, before any optional direction harmonisation:
  #   Hedges' g < 0 -> intervention mean is lower than comparator mean
  #   Hedges' g > 0 -> intervention mean is higher than comparator mean
  # =============================================================================

  df_es <- escalc(
    measure = "SMD",
    m1i = int_mean,
    sd1i = int_sd,
    n1i = int_samplesize,
    m2i = con_mean,
    sd2i = con_sd,
    n2i = con_samplesize,
    data = raw_data
  )


  # =============================================================================
  # 3. Prepare analysis data
  # =============================================================================

  my_data <- df_es %>%
    mutate(
      sei = sqrt(vi),
      studyid = factor(studyid),
      effectid = factor(effectid)
    )


  # -----------------------------------------------------------------------------
  # 3.1 Remove invalid observations
  # -----------------------------------------------------------------------------

  valid_row <- with(
    my_data,
    is.finite(yi) &
      is.finite(vi) &
      vi > 0 &
      is.finite(sei) &
      !is.na(studyid) &
      !is.na(effectid) &
      !is.na(author) &
      !is.na(Exercise_group_coded) &
      !is.na(Exercise_group_raw)
  )

  if (any(!valid_row)) {

    warning(
      sum(!valid_row),
      " row(s) were removed because required values were missing/invalid."
    )

    my_data <- my_data[
      valid_row,
      ,
      drop = FALSE
    ]
  }

  my_data <- droplevels(my_data)

  if (nrow(my_data) == 0) {
    stop("No valid observations remain after data cleaning.")
  }


  # =============================================================================
  # 4. Build Exercise Method × Timing labels from the detected Excel column
  # =============================================================================

  label_map <- my_data %>%
    distinct(
      Exercise_group_coded,
      Exercise_group_raw
    ) %>%
    arrange(
      Exercise_group_coded
    ) %>%
    mutate(
      Exercise_label = gsub(
        "_",
        " - ",
        Exercise_group_raw,
        fixed = TRUE
      )
    )

  # Check again after filtering
  if (anyDuplicated(label_map$Exercise_group_coded)) {
    stop(
      "One exercise-group code maps to multiple labels after cleaning. Please check the Excel file."
    )
  }

  # Join readable labels back to analysis data
  my_data <- my_data %>%
    left_join(
      label_map %>%
        select(
          Exercise_group_coded,
          Exercise_label
        ),
      by = "Exercise_group_coded"
    )

  # Order groups according to their numeric code
  # (existing code on Sheet 1; automatically generated code on Sheets 2/3)
  group_levels <- label_map$Exercise_label

  my_data <- my_data %>%
    mutate(
      Exercise_group = factor(
        Exercise_label,
        levels = group_levels
      )
    )


  # =============================================================================
  # 5. Describe subgroup evidence
  # =============================================================================

  group_counts <- my_data %>%
    group_by(
      Exercise_group_coded,
      Exercise_group
    ) %>%
    summarise(
      N_effect_sizes = n(),
      N_studies = n_distinct(studyid),
      .groups = "drop"
    ) %>%
    arrange(
      Exercise_group_coded
    )

  cat("\n============================================================\n")
  cat("Exercise Method × Timing groups\n")
  cat("============================================================\n")
  print(group_counts)

  cat(
    "\nTotal effect sizes:",
    nrow(my_data),
    "\n"
  )

  cat(
    "Total studies:",
    n_distinct(my_data$studyid),
    "\n"
  )

  write.csv(
    group_counts,
    file.path(
      OUTPUT_DIR,
      paste0(
        OUTCOME_NAME,
        "_Exercise_Timing_Group_Counts.csv"
      )
    ),
    row.names = FALSE
  )


  # =============================================================================
  # 6. Priors
  # =============================================================================
  #
  # No-intercept model:
  # each population-level coefficient directly represents the pooled Hedges' g
  # for one Exercise Type × Timing subgroup.
  # =============================================================================

  priors_group <- c(

    # subgroup pooled effects
    prior(
      normal(0, 5),
      class = "b"
    ),

    # level-2 and level-3 heterogeneity SDs
    prior(
      student_t(3, 0, 2.5),
      class = "sd"
    )
  )


  # =============================================================================
  # 7. Fit Bayesian three-level subgroup meta-analysis
  # =============================================================================
  #
  # Level 1: known sampling variance via se(sei, sigma = FALSE)
  # Level 2: effect-size level heterogeneity
  # Level 3: study-level heterogeneity
  #
  # 0 + Exercise_group:
  # each coefficient = pooled effect for one subgroup
  # =============================================================================

  Exercise_timing_bayes <- brm(

    formula =
      yi | se(sei, sigma = FALSE) ~
      0 + Exercise_group +
      (1 | studyid) +
      (1 | effectid),

    data = my_data,

    family = gaussian(),

    prior = priors_group,

    chains = 4,
    cores = N_CORES,

    iter = 4000,
    warmup = 1000,

    seed = SEED,

    control = list(
      adapt_delta = 0.95,
      max_treedepth = 12
    ),

    save_pars = save_pars(
      all = TRUE
    ),

    refresh = 500
  )

  cat("\n============================================================\n")
  cat("Bayesian three-level subgroup meta-analysis\n")
  cat("============================================================\n")

  print(
    summary(
      Exercise_timing_bayes
    )
  )

  # Save fitted model
  saveRDS(
    Exercise_timing_bayes,
    file.path(
      OUTPUT_DIR,
      paste0(
        OUTCOME_NAME,
        "_Exercise_Timing_Bayesian_Model.rds"
      )
    )
  )


  # =============================================================================
  # 8. Basic MCMC diagnostics
  # =============================================================================

  model_draws <- posterior::as_draws_df(
    Exercise_timing_bayes
  )

  diagnostic_summary <- posterior::summarise_draws(
    model_draws,
    posterior::rhat,
    posterior::ess_bulk,
    posterior::ess_tail
  )

  cat("\n============================================================\n")
  cat("Basic MCMC diagnostics\n")
  cat("============================================================\n")

  cat(
    "Maximum Rhat =",
    max(
      diagnostic_summary$rhat,
      na.rm = TRUE
    ),
    "\n"
  )

  cat(
    "Minimum Bulk ESS =",
    min(
      diagnostic_summary$ess_bulk,
      na.rm = TRUE
    ),
    "\n"
  )

  cat(
    "Minimum Tail ESS =",
    min(
      diagnostic_summary$ess_tail,
      na.rm = TRUE
    ),
    "\n"
  )

  write.csv(
    diagnostic_summary,
    file.path(
      OUTPUT_DIR,
      paste0(
        OUTCOME_NAME,
        "_MCMC_Diagnostics.csv"
      )
    ),
    row.names = FALSE
  )


  # =============================================================================
  # 9. Posterior predictive check
  # =============================================================================

  set.seed(SEED)

  p_ppc <- pp_check(
    Exercise_timing_bayes,
    type = "dens_overlay",
    ndraws = 100
  ) +
    labs(
      title = "Posterior Predictive Check",
      subtitle = paste0(
        OUTCOME_FULL_NAME,
        ": Exercise Modality × Timing Model"
      )
    ) +
    theme_classic(
      base_size = 13,
      base_family = PLOT_FONT_FAMILY
    ) +
    theme(
      plot.title = element_text(
        size = FONT_TITLE,
        face = "bold",
        hjust = 0.5
      ),
      plot.subtitle = element_text(
        size = FONT_SUBTITLE,
        hjust = 0.5
      ),
      axis.title = element_text(
        size = FONT_AXIS_TITLE,
        face = "bold"
      ),
      axis.text = element_text(
        size = FONT_AXIS_TEXT,
        colour = "black"
      )
    )

  ggsave(
    filename = file.path(
      OUTPUT_DIR,
      paste0(
        OUTCOME_NAME,
        "_Exercise_Timing_Posterior_Predictive_Check.png"
      )
    ),
    plot = p_ppc,
    width = 8,
    height = 6,
    units = "in",
    dpi = 600,
    bg = "white"
  )

} else {
  if (!file.exists(MODEL_FILE)) {
    stop(
      "Saved model not found: ", MODEL_FILE,
      "\nSet MODEL_FILE to the original Bayesian_Model.rds path,",
      ' or use RUN_MODE <- "full".', call. = FALSE
    )
  }
  message("Reading saved model (no MCMC refit): ", MODEL_FILE)
  Exercise_timing_bayes <- readRDS(MODEL_FILE)
  if (!inherits(Exercise_timing_bayes, "brmsfit")) {
    stop("MODEL_FILE is not a brmsfit model.", call. = FALSE)
  }
  my_data <- Exercise_timing_bayes$data
  required_model_columns <- c("Exercise_group", "sei", "studyid", "effectid")
  if (!all(required_model_columns %in% names(my_data))) {
    stop("This saved model is not compatible with the original subgroup script.", call. = FALSE)
  }
  if (!is.factor(my_data$Exercise_group)) {
    stop("Saved model must retain its original Exercise_group factor levels.", call. = FALSE)
  }
  if (!is.factor(my_data$studyid)) my_data$studyid <- factor(my_data$studyid)
  if (!is.factor(my_data$effectid)) my_data$effectid <- factor(my_data$effectid)
  message("Outcome label in the figure is taken from DATA_SHEET: ", DATA_SHEET)
}

# =============================================================================
# 10. Obtain joint posterior distributions of subgroup pooled effects
# =============================================================================
#
# IMPORTANT:
# re_formula = NA removes study-specific/effect-specific random deviations.
# Therefore these draws represent population-level subgroup pooled effects.
# =============================================================================

group_levels <- levels(
  my_data$Exercise_group
)

rank_newdata <- data.frame(

  Exercise_group =
    factor(
      group_levels,
      levels = group_levels
    ),

  # sei does not affect the expected mean, but is included for formula consistency
  sei =
    rep(
      median(
        my_data$sei,
        na.rm = TRUE
      ),
      length(group_levels)
    ),

  # Existing levels are supplied to keep newdata fully compatible with model
  studyid =
    factor(
      rep(
        as.character(
          my_data$studyid[1]
        ),
        length(group_levels)
      ),
      levels = levels(
        my_data$studyid
      )
    ),

  effectid =
    factor(
      rep(
        as.character(
          my_data$effectid[1]
        ),
        length(group_levels)
      ),
      levels = levels(
        my_data$effectid
      )
    )
)

group_draws <- posterior_epred(

  Exercise_timing_bayes,

  newdata = rank_newdata,

  # population-level effects only
  re_formula = NA
)

colnames(group_draws) <- group_levels

cat("\n============================================================\n")
cat("Posterior subgroup draw matrix\n")
cat("============================================================\n")

cat(
  "Posterior draws:",
  nrow(group_draws),
  "\n"
)

cat(
  "Subgroups:",
  ncol(group_draws),
  "\n"
)


# =============================================================================
# 11. Posterior summary for every subgroup
# =============================================================================

posterior_mean <- colMeans(group_draws)

posterior_median <- apply(
  group_draws,
  2,
  median
)

lower_95CrI <- apply(
  group_draws,
  2,
  quantile,
  probs = 0.025
)

upper_95CrI <- apply(
  group_draws,
  2,
  quantile,
  probs = 0.975
)


# =============================================================================
# 12. Posterior probabilities of benefit
# =============================================================================
#
# For a lower-is-better outcome:
#   P(favourable)            = P(Hedges' g < 0 | data)
#   P(threshold exceeded) = P(Hedges' g < HEDGES_G_THRESHOLD | data)
#
# For the present Hedges' g analysis:
#   HEDGES_G_THRESHOLD = -0.2
# =============================================================================

if (BETTER_DIRECTION == "lower") {

  Pr_favourable <- colMeans(
    group_draws < 0
  )

  Pr_threshold_exceeded <- colMeans(
    group_draws < HEDGES_G_THRESHOLD
  )

} else if (BETTER_DIRECTION == "higher") {

  Pr_favourable <- colMeans(
    group_draws > 0
  )

  # Included only for completeness.
  # Use the corresponding positive standardized threshold if needed.
  Pr_threshold_exceeded <- colMeans(
    group_draws > abs(HEDGES_G_THRESHOLD)
  )

} else {

  stop(
    "BETTER_DIRECTION must be either 'lower' or 'higher'."
  )
}


# =============================================================================
# 13. Posterior rank for every MCMC draw
# =============================================================================
#
# Rank 1 = most effective.
# For lower-is-better outcomes: smaller/more negative Hedges' g = better.
# =============================================================================

if (BETTER_DIRECTION == "lower") {

  rank_matrix <- t(
    apply(
      group_draws,
      1,
      function(x) {
        rank(
          x,
          ties.method = "average"
        )
      }
    )
  )

} else {

  rank_matrix <- t(
    apply(
      group_draws,
      1,
      function(x) {
        rank(
          -x,
          ties.method = "average"
        )
      }
    )
  )
}

colnames(rank_matrix) <- group_levels

K <- ncol(rank_matrix)


# =============================================================================
# 14. Posterior probability of being the most effective: P(best)
# =============================================================================

if (BETTER_DIRECTION == "lower") {

  best_value_each_draw <- apply(
    group_draws,
    1,
    min
  )

} else {

  best_value_each_draw <- apply(
    group_draws,
    1,
    max
  )
}

best_matrix <- sweep(
  group_draws,
  1,
  best_value_each_draw,
  FUN = "=="
)

best_matrix <- best_matrix /
  rowSums(best_matrix)

P_best <- colMeans(best_matrix)

cat("\n============================================================\n")
cat("Check P(best)\n")
cat("============================================================\n")

cat(
  "Sum of P(best) =",
  sum(P_best),
  "\n"
)


# =============================================================================
# 15. Probability of ranking in the top 3
# =============================================================================

TOP_N <- min(3, K)

P_top3 <- colMeans(
  rank_matrix <= TOP_N
)


# =============================================================================
# 16. Posterior mean rank
# =============================================================================

Mean_rank <- colMeans(rank_matrix)


# =============================================================================
# 17. Full posterior rank probability matrix
# =============================================================================

rank_probability <- sapply(
  seq_len(K),
  function(r) {
    colMeans(
      rank_matrix == r
    )
  }
)

rownames(rank_probability) <- group_levels
colnames(rank_probability) <- paste0(
  "Rank_",
  seq_len(K)
)

write.csv(
  rank_probability,
  file.path(
    OUTPUT_DIR,
    paste0(
      OUTCOME_NAME,
      "_Exercise_Timing_Rank_Probability_Matrix.csv"
    )
  ),
  row.names = TRUE
)


# =============================================================================
# 18. Final Bayesian posterior ranking table
# =============================================================================

ranking_table <- data.frame(

  Exercise = group_levels,

  Posterior_Mean = posterior_mean,

  Posterior_Median = posterior_median,

  Lower_95CrI = lower_95CrI,

  Upper_95CrI = upper_95CrI,

  Pr_Favourable = Pr_favourable,

  Pr_Threshold_Exceeded = Pr_threshold_exceeded,

  P_best = P_best,

  P_top3 = P_top3,

  Mean_rank = Mean_rank,

  stringsAsFactors = FALSE
) %>%

  arrange(
    desc(P_best)
  ) %>%

  mutate(
    Posterior_Rank = row_number()
  ) %>%

  select(
    Posterior_Rank,
    everything()
  )

cat("\n============================================================\n")
cat("Bayesian posterior ranking table\n")
cat("============================================================\n")
print(ranking_table)

write.csv(
  ranking_table,
  file.path(
    OUTPUT_DIR,
    paste0(
      OUTCOME_NAME,
      "_Exercise_Timing_Bayesian_Posterior_Ranking.csv"
    )
  ),
  row.names = FALSE
)


# =============================================================================
# 19. Publication-friendly display table
# =============================================================================

ranking_table_display <- ranking_table %>%

  mutate(

    `Hedges' g [95% CrI]` =
      sprintf(
        "%.2f [%.2f, %.2f]",
        Posterior_Median,
        Lower_95CrI,
        Upper_95CrI
      ),

    `P(favourable)` =
      sprintf(
        "%.1f%%",
        Pr_Favourable * 100
      ),

    `P(threshold exceeded)` =
      sprintf(
        "%.1f%%",
        Pr_Threshold_Exceeded * 100
      ),

    `P(most effective)` =
      sprintf(
        "%.1f%%",
        P_best * 100
      ),

    `P(top 3)` =
      sprintf(
        "%.1f%%",
        P_top3 * 100
      ),

    `Mean rank` =
      sprintf(
        "%.2f",
        Mean_rank
      )
  ) %>%

  select(
    Posterior_Rank,
    Exercise,
    `Hedges' g [95% CrI]`,
    `P(favourable)`,
    `P(threshold exceeded)`,
    `P(most effective)`,
    `P(top 3)`,
    `Mean rank`
  )

# 使用当前阈值生成表头；默认仍为 P(Hedges' g < -0.2)。
threshold_table_value <- if (BETTER_DIRECTION == "lower") {
  HEDGES_G_THRESHOLD
} else {
  abs(HEDGES_G_THRESHOLD)
}
names(ranking_table_display)[names(ranking_table_display) == "P(threshold exceeded)"] <-
  paste0("P(Hedges' g ", if (BETTER_DIRECTION == "lower") "<" else ">", " ",
         format(threshold_table_value, trim = TRUE, scientific = FALSE), ")")

cat("\n============================================================\n")
cat("Publication-friendly ranking table\n")
cat("============================================================\n")
print(ranking_table_display)

write.csv(
  ranking_table_display,
  file.path(
    OUTPUT_DIR,
    paste0(
      OUTCOME_NAME,
      "_Exercise_Timing_Bayesian_Posterior_Ranking_Display.csv"
    )
  ),
  row.names = FALSE
)


# =============================================================================
# 20. Pairwise posterior superiority probabilities
# =============================================================================
#
# Cell [i, j] =
# posterior probability that ROW subgroup i has a more favourable effect
# than COLUMN subgroup j.
#
# For lower-is-better Hedges' g:
# P(theta_i < theta_j | data)
# =============================================================================

pairwise_probability <- matrix(

  NA_real_,

  nrow = K,

  ncol = K,

  dimnames = list(
    group_levels,
    group_levels
  )
)

for (i in seq_len(K)) {

  for (j in seq_len(K)) {

    if (i == j) {

      pairwise_probability[i, j] <- NA_real_

    } else {

      if (BETTER_DIRECTION == "lower") {

        pairwise_probability[i, j] <-
          mean(
            group_draws[, i] <
              group_draws[, j]
          ) +
          0.5 *
          mean(
            group_draws[, i] ==
              group_draws[, j]
          )

      } else {

        pairwise_probability[i, j] <-
          mean(
            group_draws[, i] >
              group_draws[, j]
          ) +
          0.5 *
          mean(
            group_draws[, i] ==
              group_draws[, j]
          )
      }
    }
  }
}

cat("\n============================================================\n")
cat("Pairwise posterior superiority probability\n")
cat("Row is more favourable than column\n")
cat("============================================================\n")
print(
  round(
    pairwise_probability,
    3
  )
)

write.csv(
  round(
    pairwise_probability,
    5
  ),
  file.path(
    OUTPUT_DIR,
    paste0(
      OUTCOME_NAME,
      "_Exercise_Timing_Pairwise_Posterior_Probability.csv"
    )
  ),
  row.names = TRUE
)


# =============================================================================
# 20.1 Identify the subgroup with highest P(best)
# =============================================================================

best_result <- ranking_table %>%
  slice_max(
    order_by = P_best,
    n = 1,
    with_ties = TRUE
  )

cat("\n============================================================\n")
cat("Highest posterior probability of being most effective\n")
cat("============================================================\n")
print(best_result)


# =============================================================================
# 20.2 Suggested interpretation printed automatically
# =============================================================================

top_group <- ranking_table$Exercise[1]
top_pbest <- ranking_table$P_best[1]
top_median <- ranking_table$Posterior_Median[1]
top_lower <- ranking_table$Lower_95CrI[1]
top_upper <- ranking_table$Upper_95CrI[1]
top_pthreshold <- ranking_table$Pr_Threshold_Exceeded[1]

cat("\n============================================================\n")
cat("Suggested interpretation\n")
cat("============================================================\n")

cat(
  top_group,
  "had the highest posterior probability (",
  sprintf("%.1f%%", top_pbest * 100),
  ") of yielding the most favourable effect on ",
  OUTCOME_FULL_NAME,
  " among the evaluated exercise modality-timing combinations. ",
  "Its pooled posterior median Hedges' g was ",
  sprintf("%.2f", top_median),
  " (95% CrI ",
  sprintf("%.2f", top_lower),
  " to ",
  sprintf("%.2f", top_upper),
  "), and the posterior probability of Hedges' g being ",
  if (BETTER_DIRECTION == "lower") "below" else "above",
  " the prespecified threshold of ",
  format(threshold_table_value, trim = TRUE, scientific = FALSE),
  " was ",
  sprintf("%.1f%%", top_pthreshold * 100),
  ".\n",
  sep = ""
)



# =============================================================================
# 21. 四联图共用函数与数据核对
# =============================================================================
# This section only changes the presentation of the existing posterior results.
# The posterior estimates, P(best), ranks and pairwise probabilities above are
# NOT replaced by values from the reference image.

text_width_pt <- function(strings, size_pt, bold = TRUE) {
  # systemfonts 的新版使用 weight；旧版使用 bold，兼容两种接口。
  args <- list(
    strings = as.character(strings), family = PLOT_FONT_FAMILY,
    size = as.numeric(size_pt), res = 72
  )
  if ("weight" %in% names(formals(systemfonts::string_width))) {
    args$weight <- if (bold) "bold" else "normal"
  } else {
    args$bold <- bold
  }
  ans <- tryCatch(
    do.call(systemfonts::string_width, args),
    error = function(e) nchar(strings, type = "width") * as.numeric(size_pt) * 0.55
  )
  as.numeric(ans)
}

wrap_labels_pt <- function(x, size_pt = FONT_PT["group"],
                           max_width_pt = LABEL_MAX_WIDTH_PT) {
  # 只插入换行，不改组名、不合并不同组、不替换运动方式缩写。
  vapply(as.character(x), function(s) {
    if (is.na(s) || !nzchar(s)) return("")
    words <- strsplit(trimws(gsub("[[:space:]]+", " ", s)), " ", fixed = TRUE)[[1]]
    result <- character(0)
    current <- ""
    for (word in words) {
      trial <- if (nzchar(current)) paste(current, word) else word
      if (nzchar(current) && text_width_pt(trial, size_pt) > max_width_pt) {
        result <- c(result, current)
        current <- word
      } else {
        current <- trial
      }
    }
    paste(c(result, current), collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
}

contrast_text_colour <- function(hex) {
  # 深色格白字、浅色格黑字；不再在深蓝/深紫格子中使用难辨认的黑字。
  hex[is.na(hex)] <- "#FFFFFF"
  rgb <- grDevices::col2rgb(hex) / 255
  linear <- ifelse(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
  lum <- as.numeric(c(0.2126, 0.7152, 0.0722) %*% linear)
  ifelse(lum > 0.179, "#111111", "#FFFFFF")
}

theme_reference <- function() {
  theme_classic(base_size = unname(FONT_PT["group"]),
                base_family = PLOT_FONT_FAMILY) +
    theme(
      text = element_text(family = PLOT_FONT_FAMILY, colour = "black"),
      axis.title = element_text(
        size = unname(FONT_PT["axis_title"]), face = "bold", colour = "black"
      ),
      axis.title.x = element_text(margin = margin(t = 9 * FONT_SCALE)),
      axis.title.y = element_text(margin = margin(r = 7 * FONT_SCALE)),
      axis.text = element_text(
        size = unname(FONT_PT["axis_tick"]), face = "bold", colour = "black"
      ),
      axis.text.y = element_text(
        size = unname(FONT_PT["group"]), face = "bold", colour = "black",
        lineheight = 0.95, margin = margin(r = 6 * FONT_SCALE)
      ),
      axis.line = element_line(colour = "grey35", linewidth = 0.45),
      axis.ticks = element_line(colour = "grey35", linewidth = 0.40),
      axis.ticks.length = grid::unit(3, "pt"),
      panel.grid = element_blank(),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.background = element_rect(fill = "white", colour = NA),
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      legend.position = "right",
      legend.title = element_text(
        size = unname(FONT_PT["legend_title"]), face = "bold", lineheight = 1.0
      ),
      legend.text = element_text(
        size = unname(FONT_PT["legend_text"]), face = "bold", colour = "black"
      ),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.spacing = grid::unit(5 * FONT_SCALE, "pt"),
      legend.background = element_rect(fill = "white", colour = NA),
      plot.caption = element_text(
        size = unname(FONT_PT["caption"]), face = "bold", colour = "black",
        hjust = 0, lineheight = 1.12, margin = margin(t = 7 * FONT_SCALE)
      ),
      plot.caption.position = "plot",
      # 顶部留出 A-D 字母的位置，避免字母与第一行组名重叠。
      plot.margin = margin(42 * FONT_SCALE, 8, 10, 5, unit = "pt")
    )
}

probability_guide <- function() {
  guide_colourbar(
    title.position = "top", title.hjust = 0,
    barheight = grid::unit(1.25, "in"),
    barwidth = grid::unit(0.13, "in"),
    ticks = FALSE
  )
}

ranking_order <- as.character(ranking_table$Exercise)
K <- length(ranking_order)
if (K < 1L || anyDuplicated(ranking_order)) {
  stop("Ranking results must contain at least one uniquely labelled group.", call. = FALSE)
}
if (!is.matrix(group_draws) || nrow(group_draws) < 2L || any(!is.finite(group_draws))) {
  stop("group_draws must be a finite posterior draw matrix.", call. = FALSE)
}
if (!all(ranking_order %in% colnames(group_draws)) ||
    !all(ranking_order %in% rownames(rank_probability)) ||
    !all(ranking_order %in% rownames(pairwise_probability)) ||
    !all(ranking_order %in% colnames(pairwise_probability))) {
  stop("Group labels are inconsistent across the posterior objects.", call. = FALSE)
}
if (ncol(rank_probability) != K) {
  stop("Rank-probability matrix must have one column for every possible rank.", call. = FALSE)
}
if (abs(sum(ranking_table$P_best) - 1) > 1e-6) {
  warning("P(best) does not sum to one; review the posterior ranking calculations.")
}
if (any(abs(rowSums(rank_probability) - 1) > 1e-6)) {
  warning("Some rank probabilities do not sum to one; check tied posterior ranks.")
}

label_lookup <- setNames(wrap_labels_pt(ranking_order), ranking_order)
label_y <- function(x) unname(label_lookup[as.character(x)])
label_x_pairwise <- function(x) {
  wrap_labels_pt(x, size_pt = FONT_PT["heat_x"], max_width_pt = 108 * FONT_SCALE)
}

figure_width <- FIG_WIDTH_IN
figure_height <- FIG_HEIGHT_IN
if (AUTO_EXPAND_FOR_MANY_GROUPS && K > 9L) {
  figure_width <- figure_width + 0.75 * (K - 9L)
  figure_height <- figure_height + 0.70 * (K - 9L)
}

# 字体回退成更宽的 Arial 等字体时，按真实文字宽度检查 A/C 格子。
# 宁可稍增画布，不缩小字号，也不让 "100%" 挤到相邻格子。
if (AUTO_EXPAND_FOR_MANY_GROUPS) {
  all_y_lines <- unlist(strsplit(unname(label_lookup), "\n"), use.names = FALSE)
  y_labels_width <- max(text_width_pt(all_y_lines, FONT_PT["group"]))
  number_width <- max(text_width_pt(c("0%", "25%", "50%", "75%", "100%"),
                                   FONT_PT["heat_number"]))
  legend_width <- max(text_width_pt(c("Posterior", "Probability"),
                                   FONT_PT["legend_title"])) + 5 * FONT_SCALE
  axis_and_margins <- (5 + 8 + 6 + 7 + 5) * FONT_SCALE +
    1.3 * unname(FONT_PT["axis_title"])
  required_half_width_pt <- y_labels_width + legend_width + axis_and_margins +
    K * (number_width + 3 * FONT_SCALE)
  required_width_in <- 2 * required_half_width_pt / 72
  if (required_width_in > figure_width) {
    message("Canvas widened for the selected font: ",
            round(figure_width, 2), " -> ", round(required_width_in, 2), " inches.")
    # 同比例扩大高度，保持接近参考图的整体长宽比。
    figure_height <- figure_height * required_width_in / figure_width
    figure_width <- required_width_in
  }
}

# 最长标签需要三行以上时，仅增加高度，避免将组名字体越缩越小。
max_label_lines <- max(vapply(strsplit(unname(label_lookup), "\n"), length, integer(1)))
if (AUTO_EXPAND_FOR_MANY_GROUPS && max_label_lines > 2L) {
  figure_height <- figure_height + 0.65 * (max_label_lines - 2L)
}

# =============================================================================
# 22. A: Pairwise posterior superiority probability heatmap
# =============================================================================
pairwise_df <- as.data.frame(as.table(
  pairwise_probability[ranking_order, ranking_order, drop = FALSE]
))
names(pairwise_df) <- c("Row_Exercise", "Column_Exercise", "Probability")

pairwise_palette <- scales::div_gradient_pal(
  low = "#2166AC", mid = "#FFFFFF", high = "#B2182B", space = "Lab"
)

pairwise_df <- pairwise_df %>%
  mutate(
    Row_Exercise = factor(Row_Exercise, levels = rev(ranking_order)),
    Column_Exercise = factor(Column_Exercise, levels = ranking_order),
    Label = ifelse(is.na(Probability), "", sprintf("%.0f%%", Probability * 100)),
    Text_colour = contrast_text_colour(pairwise_palette(Probability))
  )

p_pairwise <- ggplot(
  pairwise_df, aes(x = Column_Exercise, y = Row_Exercise, fill = Probability)
) +
  geom_tile(colour = "white", linewidth = 0.30) +
  geom_text(
    aes(label = Label, colour = Text_colour),
    size = pt_to_mm(FONT_PT["heat_number"]),
    family = PLOT_FONT_FAMILY, fontface = "bold", show.legend = FALSE
  ) +
  scale_colour_identity() +
  scale_fill_gradient2(
    low = "#2166AC", mid = "#FFFFFF", high = "#B2182B",
    midpoint = 0.5, limits = c(0, 1), na.value = "white",
    breaks = c(0, 0.25, 0.5, 0.75, 1),
    labels = scales::percent_format(accuracy = 1),
    name = "Posterior\nProbability", guide = probability_guide()
  ) +
  scale_x_discrete(
    limits = ranking_order, labels = label_x_pairwise,
    expand = expansion(add = 0), drop = FALSE
  ) +
  scale_y_discrete(
    limits = rev(ranking_order), labels = label_y,
    expand = expansion(add = 0), drop = FALSE
  ) +
  labs(x = "Comparator", y = "Exercise Modality \u00d7 Timing") +
  theme_reference() +
  theme(
    axis.text.x = element_text(
      size = unname(FONT_PT["heat_x"]), face = "bold", colour = "black",
      angle = 45, hjust = 1, vjust = 1, lineheight = 0.96,
      margin = margin(t = 4 * FONT_SCALE)
    ),
    axis.ticks.y = element_blank(),
    axis.ticks.x = element_blank()
  )

# =============================================================================
# 23. B: Posterior probability of being the most effective
# =============================================================================
plot_best_data <- ranking_table %>%
  mutate(Exercise = factor(Exercise, levels = rev(ranking_order)))

best_xmax <- max(0.05, max(plot_best_data$P_best) * 1.18)
best_breaks <- if (best_xmax >= 0.5) {
  seq(0, 1, by = 0.25)
} else {
  pretty(c(0, best_xmax), n = 4)
}
best_breaks <- best_breaks[best_breaks >= 0 & best_breaks <= min(1, best_xmax)]

p_best <- ggplot(plot_best_data, aes(x = P_best, y = Exercise, fill = P_best)) +
  geom_col(width = 0.70, orientation = "y") +
  geom_text(
    aes(x = P_best + 0.012 * best_xmax, label = sprintf("%.1f%%", P_best * 100)),
    hjust = 0, size = pt_to_mm(FONT_PT["bar_number"]),
    family = PLOT_FONT_FAMILY, fontface = "bold", colour = "black"
  ) +
  scale_fill_viridis_c(option = "plasma", direction = 1, guide = "none") +
  scale_x_continuous(
    limits = c(0, best_xmax), breaks = best_breaks,
    labels = scales::percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_discrete(
    limits = rev(ranking_order), labels = label_y,
    expand = expansion(add = 0.55), drop = FALSE
  ) +
  coord_cartesian(clip = "off") +
  labs(x = "Posterior Probability of Being Most Effective", y = NULL) +
  theme_reference() +
  theme(
    axis.ticks.y = element_blank(),
    plot.margin = margin(42 * FONT_SCALE, 22 * FONT_SCALE, 10, 5, unit = "pt")
  )

# =============================================================================
# 24. C: Full posterior rank probability heatmap
# =============================================================================
rank_probability_df <- as.data.frame(rank_probability) %>%
  mutate(Exercise = rownames(rank_probability)) %>%
  pivot_longer(
    cols = starts_with("Rank_"), names_to = "Rank", values_to = "Probability"
  ) %>%
  mutate(
    Rank = as.integer(sub("Rank_", "", Rank)),
    Exercise = factor(Exercise, levels = rev(ranking_order)),
    Label = sprintf("%.0f%%", Probability * 100)
  )

rank_fill_max <- max(rank_probability_df$Probability, na.rm = TRUE)
if (!is.finite(rank_fill_max) || rank_fill_max <= 0) rank_fill_max <- 1
rank_palette <- scales::col_numeric(
  palette = viridisLite::plasma(256), domain = c(0, rank_fill_max)
)
rank_probability_df$Text_colour <- contrast_text_colour(
  rank_palette(rank_probability_df$Probability)
)
rank_breaks <- pretty(c(0, rank_fill_max), n = 4)
rank_breaks <- rank_breaks[rank_breaks >= 0 & rank_breaks <= rank_fill_max]

p_rank <- ggplot(rank_probability_df, aes(x = Rank, y = Exercise, fill = Probability)) +
  geom_tile(colour = "white", linewidth = 0.30, width = 1, height = 1) +
  geom_text(
    aes(label = Label, colour = Text_colour),
    size = pt_to_mm(FONT_PT["heat_number"]),
    family = PLOT_FONT_FAMILY, fontface = "bold", show.legend = FALSE
  ) +
  scale_colour_identity() +
  scale_fill_viridis_c(
    option = "plasma", limits = c(0, rank_fill_max),
    breaks = rank_breaks, labels = scales::percent_format(accuracy = 1),
    name = "Posterior\nProbability", guide = probability_guide()
  ) +
  scale_x_continuous(
    breaks = seq_len(K), limits = c(0.5, K + 0.5),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_discrete(
    limits = rev(ranking_order), labels = label_y,
    expand = expansion(add = 0), drop = FALSE
  ) +
  labs(x = "Posterior Rank", y = NULL) +
  theme_reference() +
  theme(axis.ticks.y = element_blank())

# =============================================================================
# 25. D: Posterior densities, 95% CrI, median and threshold probability
# =============================================================================
# optional = TRUE 保留带空格、斜线或连字符的原始列名，防止分组标签被改写。
posterior_long <- as.data.frame(group_draws, optional = TRUE) %>%
  mutate(.draw = seq_len(n())) %>%
  pivot_longer(cols = -.draw, names_to = "Exercise", values_to = "Hedges_g") %>%
  mutate(Exercise = factor(Exercise, levels = rev(ranking_order)))

# 短标签仅将 Hedges' g 简写为 g；概率本身仍来自原后验抽样。
threshold_for_plot <- if (BETTER_DIRECTION == "lower") {
  HEDGES_G_THRESHOLD
} else {
  abs(HEDGES_G_THRESHOLD)
}
threshold_symbol <- if (BETTER_DIRECTION == "lower") "<" else ">"
threshold_string <- format(threshold_for_plot, trim = TRUE, scientific = FALSE)

summary_df <- ranking_table %>%
  mutate(
    Exercise = factor(Exercise, levels = rev(ranking_order)),
    Pthreshold_text = paste0(
      "P(g ", threshold_symbol, " ", threshold_string, ") = ",
      sprintf("%.1f%%", Pr_Threshold_Exceeded * 100)
    )
  )

# 展示范围按各组后验 0.05%-99.95% 分位数确定，并始终包含 0 和阈值。
# 只是限制密度估计绘制网格；没有删除用于计算后验概率或 95% CrI 的抽样。
ridge_quantiles <- apply(group_draws, 2, quantile, probs = c(0.0005, 0.9995))
effect_limits <- range(ridge_quantiles, 0, threshold_for_plot, finite = TRUE)
effect_range <- diff(effect_limits)
if (!is.finite(effect_range) || effect_range <= 0) effect_range <- 1
ridge_xmin <- effect_limits[1] - 0.05 * effect_range
ridge_xmax <- effect_limits[2] + 0.05 * effect_range
text_x <- ridge_xmax + 0.035 * (ridge_xmax - ridge_xmin)

# 右侧概率文字预留真实物理宽度；不会为了放文字而拉长效应量坐标轴。
right_label_width <- max(text_width_pt(
  summary_df$Pthreshold_text, FONT_PT["ridge_probability"]
))
ridge_right_margin <- right_label_width + 18 * FONT_SCALE

p_ridge <- ggplot(posterior_long, aes(x = Hedges_g, y = Exercise, fill = after_stat(x)))

if (SHADE_THRESHOLD_REGION) {
  if (BETTER_DIRECTION == "lower") {
    p_ridge <- p_ridge + annotate(
      "rect", xmin = ridge_xmin, xmax = threshold_for_plot,
      ymin = -Inf, ymax = Inf, fill = "#2E8B57", alpha = 0.035
    )
  } else {
    p_ridge <- p_ridge + annotate(
      "rect", xmin = threshold_for_plot, xmax = ridge_xmax,
      ymin = -Inf, ymax = Inf, fill = "#2E8B57", alpha = 0.035
    )
  }
}

p_ridge <- p_ridge +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.45, colour = "grey50") +
  geom_vline(
    xintercept = threshold_for_plot, linetype = "dotted",
    linewidth = 0.65, colour = "#C00000"
  ) +
  ggridges::stat_density_ridges(
    geom = "density_ridges_gradient",
    scale = RIDGE_SCALE,
    rel_min_height = 0.003,
    from = ridge_xmin,
    to = ridge_xmax,
    n = 1024,
    na.rm = TRUE,
    linewidth = 0.38,
    colour = "grey20",
    show.legend = FALSE
  ) +
  geom_segment(
    data = summary_df,
    aes(x = Lower_95CrI, xend = Upper_95CrI, y = Exercise, yend = Exercise),
    inherit.aes = FALSE, linewidth = 0.65, colour = "black"
  ) +
  geom_point(
    data = summary_df, aes(x = Posterior_Median, y = Exercise),
    inherit.aes = FALSE, shape = 21, size = 1.8, stroke = 0.35,
    fill = "white", colour = "black"
  ) +
  geom_text(
    data = summary_df, aes(x = text_x, y = Exercise, label = Pthreshold_text),
    inherit.aes = FALSE, hjust = 0,
    size = pt_to_mm(FONT_PT["ridge_probability"]),
    family = PLOT_FONT_FAMILY, fontface = "bold", colour = "black"
  ) +
  scale_fill_viridis_c(
    option = "plasma", direction = 1,
    limits = c(ridge_xmin, ridge_xmax), guide = "none"
  ) +
  scale_x_continuous(
    breaks = function(x) {
      b <- pretty(c(ridge_xmin, ridge_xmax), n = 4)
      b[b >= ridge_xmin & b <= ridge_xmax]
    },
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_discrete(
    limits = rev(ranking_order), labels = label_y,
    expand = expansion(add = c(0.5, 1.10)), drop = FALSE
  ) +
  coord_cartesian(xlim = c(ridge_xmin, ridge_xmax), clip = "off") +
  labs(
    x = "Hedges' g", y = NULL,
    caption = paste0(
      "Dashed grey line: no effect (g = 0).\n",
      "Dotted red line: prespecified threshold (g = ", threshold_string, ")."
    )
  ) +
  theme_reference() +
  theme(
    axis.ticks.y = element_blank(),
    plot.margin = margin(42 * FONT_SCALE, ridge_right_margin, 10, 5, unit = "pt")
  )
# API reference: https://wilkelab.org/ggridges/reference/stat_density_ridges.html
# Gradient fills cannot use alpha; opacity is deliberately not specified.

# =============================================================================
# 26. 组合成参考图同样的 A-B / C-D 布局
# =============================================================================
# 不强行对齐 A/B 底部：A 有倾斜组名，需要比 B 更多的底部空间。
# 合并的是 ggplot/grob 对象，不是把已有低分辨率图片缩小后拼接。
p_ABCD <- cowplot::plot_grid(
  p_pairwise, p_best, p_rank, p_ridge,
  ncol = 2, nrow = 2, byrow = TRUE,
  labels = c("A", "B", "C", "D"),
  label_size = unname(FONT_PT["panel"]),
  label_fontfamily = PLOT_FONT_FAMILY,
  label_fontface = "plain", label_colour = "black",
  label_x = 0.02, label_y = 0.995, hjust = 0, vjust = 1,
  rel_widths = c(1, 1), rel_heights = c(1.04, 1.00),
  align = "none"
) + theme(plot.background = element_rect(fill = "white", colour = NA))
# API reference: https://wilkelab.org/cowplot/reference/plot_grid.html

# =============================================================================
# 27. 输出：600 dpi PNG + PDF + 可选 TIFF + 四个独立面板
# =============================================================================
save_plot_files <- function(plot_object, stem, width, height, preview = FALSE) {
  png_file <- paste0(stem, ".png")
  ggplot2::ggsave(
    filename = png_file, plot = plot_object, device = ragg::agg_png,
    width = width, height = height, units = "in", dpi = EXPORT_DPI,
    bg = "white", limitsize = FALSE
  )
  if (isTRUE(capabilities("cairo"))) {
    ggplot2::ggsave(
      filename = paste0(stem, ".pdf"), plot = plot_object,
      device = grDevices::cairo_pdf, family = PLOT_FONT_FAMILY,
      width = width, height = height, units = "in", bg = "white",
      limitsize = FALSE
    )
  } else {
    warning("Cairo is unavailable: PNG saved, PDF skipped. Enable Cairo to export PDF.")
  }
  if (SAVE_TIFF) {
    ggplot2::ggsave(
      filename = paste0(stem, ".tiff"), plot = plot_object,
      device = ragg::agg_tiff, compression = "lzw",
      width = width, height = height, units = "in", dpi = EXPORT_DPI,
      bg = "white", limitsize = FALSE
    )
  }
  if (preview) {
    ggplot2::ggsave(
      filename = paste0(stem, "_Preview.png"), plot = plot_object,
      device = ragg::agg_png, width = width, height = height, units = "in",
      dpi = 150, bg = "white", limitsize = FALSE
    )
  }
  invisible(png_file)
}

main_stem <- file.path(FIGURE_DIR, paste0(OUTCOME_NAME, "_Figure_ABCD"))
save_plot_files(p_ABCD, main_stem, figure_width, figure_height, preview = SAVE_PREVIEW)

if (SAVE_SINGLE_PANELS) {
  panel_plots <- list(
    A_Pairwise_Superiority = p_pairwise,
    B_Probability_Most_Effective = p_best,
    C_Rank_Probability = p_rank,
    D_Posterior_Distributions = p_ridge
  )
  # 单图与其在四联图中的物理尺寸一致，字号不变。
  for (i in seq_along(panel_plots)) {
    panel_height <- figure_height * if (i <= 2L) 1.04 / 2.04 else 1 / 2.04
    save_plot_files(
      panel_plots[[i]],
      file.path(FIGURE_DIR, paste0(OUTCOME_NAME, "_", names(panel_plots)[i])),
      width = figure_width / 2, height = panel_height
    )
  }
}

saveRDS(
  list(
    group_draws = group_draws, ranking_table = ranking_table,
    rank_probability = rank_probability, pairwise_probability = pairwise_probability,
    outcome = OUTCOME_FULL_NAME, direction = BETTER_DIRECTION,
    threshold = HEDGES_G_THRESHOLD, font_family = PLOT_FONT_FAMILY,
    font_pt = FONT_PT, figure_width_in = figure_width, figure_height_in = figure_height
  ),
  file.path(FIGURE_DIR, paste0(OUTCOME_NAME, "_Figure_ABCD_Plot_Input.rds"))
)

figure_notes <- c(
  "Figure: Bayesian subgroup posterior ranking (not network meta-analysis/SUCRA).",
  paste0("Outcome: ", OUTCOME_FULL_NAME),
  paste0("Run mode: ", RUN_MODE),
  paste0("Font actually used: ", PLOT_FONT_FAMILY),
  paste0("Font scale: ", FONT_SCALE),
  paste0("Figure dimensions (inches): ", figure_width, " x ", figure_height),
  paste0("PNG resolution: ", EXPORT_DPI, " dpi"),
  "Panel A: probability that the row subgroup is more favourable than the column subgroup.",
  "Panel B: posterior probability of being the most effective (P[best]).",
  "Panel C: posterior rank probability; rank 1 is the most effective.",
  "Panel D: posterior densities; white circles = medians; black segments = 95% CrI.",
  paste0("Panel D right labels: P(g ", threshold_symbol, " ", threshold_string, ")."),
  "The reference image controls styling only; all numbers come from the model.",
  "All panels use the same P(best)-based row ordering; wrapped labels retain their wording.",
  "Density display: 0.05%-99.95% posterior quantile range plus 5% padding, including 0 and threshold.",
  "Full posterior draws, not truncated draws, are used for all posterior summaries/probabilities.",
  "For font-only changes, set RUN_MODE to saved_model and keep MODEL_FILE at the saved fit.",
  "Do not reuse a saved model after changing the input data, effect coding or model specification.",
  "Acute/chronic datasets with the same worksheet name should use separate working directories.",
  "",
  "Font sizes in pt:",
  paste(names(FONT_PT), format(unname(FONT_PT), trim = TRUE), sep = " = "),
  "",
  capture.output(sessionInfo())
)
writeLines(figure_notes, file.path(FIGURE_DIR, "Figure_ABCD_Settings_and_Session.txt"), useBytes = TRUE)

if (PRINT_TO_PLOTS_PANE) {
  tryCatch(
    print(p_ABCD),
    error = function(e) message("Plot-pane preview unavailable; saved images are available in Figure_ABCD.")
  )
}

cat("\n============================================================\n")
cat("A-D figure completed.\n")
cat("Output folder: ", normalizePath(FIGURE_DIR, winslash = "/", mustWork = TRUE), "\n", sep = "")
cat("Main figure:   ", basename(paste0(main_stem, ".png")), "\n", sep = "")
cat("Font:          ", PLOT_FONT_FAMILY, "\n", sep = "")
cat("Dimensions:    ", figure_width, " x ", figure_height, " inches\n", sep = "")
cat("For font-only revisions: RUN_MODE <- \"saved_model\".\n")
cat("Use the saved PNG/PDF for size and clarity checks, not a narrow RStudio plot pane.\n")
cat("============================================================\n")
