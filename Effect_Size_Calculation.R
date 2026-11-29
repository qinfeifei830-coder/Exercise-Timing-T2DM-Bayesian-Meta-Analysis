library(writexl)
library(readxl)
library(metafor)

my_data <- read_excel("Chronic1.xlsx",sheet = "Basal and Overall Glycemic Cont")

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

df_es <- calculate_hedges_g(my_data)

write_xlsx(
  df_es ,
  path = "C:/Users/26069/Desktop/血糖贝叶斯/result1.xlsx"
)