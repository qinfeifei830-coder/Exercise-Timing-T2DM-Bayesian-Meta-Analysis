# ============================================================
# V4 交点 / 峰谷文字进一步放大版：统一 size = 4.8
# 新拟合：完整 source 本文件后，原有模型调用方式不变。
# 旧图重绘：先显示目标图，再运行 p_fixed <- redraw_key_labels()。
# 峰谷文字不再有独立字号和字重，避免与交点文字设置不一致。
# source 后应显示“已加载 V4：交点与峰谷统一字号 4.8、加粗，仅颜色不同。”
# ============================================================

# ============================================================
# Bayesian Meta-regression
# FINAL VERSION
#
# 自动运行 4 种模型：
#
# 1. Linear
# 2. Quadratic polynomial
# 3. Cubic polynomial
# 4. Restricted cubic spline (3 knots)
#
# 自动输出：
#
# 1. 四张 Bayesian 拟合图
#    - 95% / 80% / 50% Bayesian credible intervals
#    - Hedges’ g = -0.2 与 Hedges’ g = 0 双参考线
#    - 仅用 95% CrI 上限 Upper95 × Hedges’ g=-0.2 / 0 的交点及具体数值
#    - Linear 每条参考线只保留 1 个稳定阈值交点，避免重复竖线
#    - 默认不绘制 RCS knot 竖线，避免与真正的 95% CrI 交点混淆
#    - Quadratic / Cubic / RCS 自动标最低点或最高点
#    - 默认删除所有特殊标记点和原始效应量散点
#    - 关键位置使用类似示例图的写法：
#         1030
#         Hedges’ g=-0.47, 95% CrI: -0.68 to -0.26
#    - 自动识别观测范围内部真正的局部峰值/谷值，并自动去除同一峰顶附近的重复假转折点
#      Quadratic 最多1条；Cubic 最多2条；RCS 对相邻候选峰谷自动合并
#    - 不使用方框
# 2. 四个模型完整 summary()
# 3. LOOIC
# 4. SE(LOOIC)
# 5. Delta LOOIC
# 6. WAIC
# 7. SE(WAIC)
# 8. Delta WAIC
# 9. ELPD_LOO
# 10. p_LOO
# 11. ELPD_WAIC
# 12. p_WAIC
# 13. RCS 3 knots
# 14. CSV 模型比较表
# 15. TXT 完整报告
#
# ★ 自动把 moderator / yi / vi / sei 转成 numeric
#
# ============================================================



# ============================================================
# 0. Packages
# ============================================================

library(brms)
library(ggplot2)
library(dplyr)
library(viridis)
library(splines)
library(loo)



# ============================================================
# V4：交点、峰值和谷值共用同一个文字图层构造函数。
# 只保留颜色区别：交点为黑色，峰谷为深红色。
# 字号、字重、字体族、行距、透明度均由这里唯一的一组参数控制。
# ============================================================
bayes_key_label_style <- function() {
  list(
    size = 4.8,  # 交点与峰谷的两行文字同步放大；较上一版 3.6 增大约 33%
    fontface = "bold",
    family = "sans",
    lineheight = 1.05,
    alpha = 1
  )
}

bayes_key_label_layer <- function(data, colour) {
  if (!is.data.frame(data) ||
      !all(c("x", "Label_y", "Label") %in% names(data))) {
    stop("关键点数据必须包含 x、Label_y 和 Label 三列。", call. = FALSE)
  }

  do.call(
    ggplot2::geom_text,
    c(
      list(
        data = data,
        mapping = ggplot2::aes(x = x, y = Label_y, label = Label),
        colour = colour,
        hjust = 0.5,
        vjust = 1,
        inherit.aes = FALSE,
        show.legend = FALSE
      ),
      bayes_key_label_style()
    )
  )
}


# ============================================================
# 1. 数值变量清洗函数
#
# 自动处理：
#
# "23.5" -> 23.5
# "30"   -> 30
# "NA"   -> NA
# "N/A"  -> NA
# ""     -> NA
# " "    -> NA
#
# ★★★★★ 不需要修改 ★★★★★
# ============================================================

to_numeric_clean <- function(x) {

  x <- trimws(
    as.character(x)
  )


  # 常见的字符型缺失值
  x[
    x %in% c(
      "",
      "NA",
      "N/A",
      "na",
      "n/a",
      "NaN",
      "nan",
      "NULL",
      "null",
      "."
    )
  ] <- NA_character_


  # 如果 Excel 数值里面带逗号，例如 1,200
  x <- gsub(
    ",",
    "",
    x,
    fixed = TRUE
  )


  suppressWarnings(
    as.numeric(x)
  )

}



# ============================================================
# PART 1
#
# 单个 Bayesian 模型拟合 + 绘图
#
# ★★★★★ 这一整部分以后不要改 ★★★★★
# ============================================================

bayes_meta_plot <- function(

    data,

    moderator,

    model = "linear",

    xlab = NULL,

    ylab = "SMD (Hedges’ g)",

    filename = NULL,

    save_plot = TRUE,

    # ★ 默认不显示 RCS knots 竖线：保证图中竖线只用于 95% CrI 上限交点
    show_knots = FALSE,

    # ★ 是否显示原始效应量气泡点
    #   FALSE = 按你的参考图，不显示任何散点
    #   TRUE  = 显示原始 effect-size 气泡点
    show_effect_points = FALSE,

    # ★ 第一条参考效应线：Hedges’ g = -0.2
    #   作为主要效应阈值
    reference_value = -0.2,

    # ★ 第二条参考效应线：Hedges’ g = 0
    #   与 -0.2 使用完全相同的 95% CrI 交点判定逻辑
    secondary_reference_value = 0,

    # ★ 参考线（TRUE 时同时显示 -0.2 和 0 两条线）
    show_null_line = TRUE,

    # ★ 交点标注
    # 95% CrI 边界与参考线（默认 Hedges’ g = -0.2）的交点
    #    这对应你示例图中左右两条“显著区间边界”竖线
    show_null_cri_crossings = TRUE,

    # ★ 非线性模型（Quadratic / Cubic / RCS）标出峰值/谷值
    #   Linear 不参与极值识别，只显示 95% CrI 上限与 0 / -0.2 的交点
    show_extreme = TRUE,

    # ★ 只标出观测范围内部的峰值/谷值
    # TRUE  = 如果极值落在预测范围左右边界，则不标
    # FALSE = 即使极值落在边界也标
    show_extreme_inside_only = TRUE,

    # "auto"：reference_value<0 自动找最低点；reference_value>0 自动找最高点
    # 也可手动设为 "min" 或 "max"
    extreme_direction = "auto",

    # ★ 输出图片尺寸（英寸）
    # 恢复原始版本大小：8 × 6 inch
    plot_width = 8,

    plot_height = 6

) {


  # ==========================================================
  # 1. 模型类型
  # ==========================================================

  model <- match.arg(

    model,

    choices = c(
      "linear",
      "quadratic",
      "cubic",
      "rcs"
    )

  )


  extreme_direction <- match.arg(
    extreme_direction,
    choices = c(
      "auto",
      "min",
      "max"
    )
  )


  if (
    length(reference_value) != 1 ||
    !is.numeric(reference_value) ||
    !is.finite(reference_value)
  ) {
    stop("reference_value 必须是一个有限数值，例如 -0.2。")
  }

  if (
    length(secondary_reference_value) != 1 ||
    !is.numeric(secondary_reference_value) ||
    !is.finite(secondary_reference_value)
  ) {
    stop("secondary_reference_value 必须是一个有限数值，例如 0。")
  }


  # ==========================================================
  # 2. 数据
  # ==========================================================

  df <- data


  n_original <- nrow(df)



  # ==========================================================
  # 3. 检查必要变量
  #
  # sei 可以不存在，因为可以从 vi 自动计算
  # ==========================================================

  required_variables <- c(

    moderator,

    "yi",

    "vi",

    "studyid",

    "effectid"

  )


  missing_variables <-

    required_variables[
      !required_variables %in% names(df)
    ]


  if (length(missing_variables) > 0) {

    stop(

      paste0(

        "\n数据中缺少以下变量：\n",

        paste(
          missing_variables,
          collapse = ", "
        ),

        "\n\n请运行 names(my_data) 检查真实列名。"

      )

    )

  }



  # ==========================================================
  # 4. ★★★★★ 强制转 numeric ★★★★★
  #
  # 这是专门解决 BMI / Age / Duration 等
  # 被 Excel 读成 character 的问题
  # ==========================================================


  # ----------------------------------------------------------
  # moderator
  # ----------------------------------------------------------

  df[[moderator]] <-
    to_numeric_clean(
      df[[moderator]]
    )


  # ----------------------------------------------------------
  # yi
  # ----------------------------------------------------------

  df$yi <-
    to_numeric_clean(
      df$yi
    )


  # ----------------------------------------------------------
  # vi
  # ----------------------------------------------------------

  df$vi <-
    to_numeric_clean(
      df$vi
    )



  # ==========================================================
  # 5. sei
  #
  # 没有 sei -> sqrt(vi)
  # 有 sei   -> 强制 numeric
  # ==========================================================

  if (!"sei" %in% names(df)) {

    df$sei <- sqrt(
      df$vi
    )

  } else {

    df$sei <-
      to_numeric_clean(
        df$sei
      )

  }



  # ==========================================================
  # 6. 显示 numeric 转换结果
  # ==========================================================

  cat(

    "\n",
    "------------------------------------------------------------\n",

    "Moderator: ", moderator, "\n",

    "转换后类型: ",
    class(df[[moderator]])[1],
    "\n",

    "原始效应量数量: ",
    n_original,
    "\n",

    "非缺失 ",
    moderator,
    " 数量: ",
    sum(!is.na(df[[moderator]])),
    "\n",

    "不同 ",
    moderator,
    " 取值数量: ",
    length(
      unique(
        na.omit(
          df[[moderator]]
        )
      )
    ),
    "\n",

    "------------------------------------------------------------\n",

    sep = ""

  )



  # ==========================================================
  # 7. 删除缺失/异常数据
  # ==========================================================

  df <- df %>%

    filter(

      !is.na(.data[[moderator]]),

      !is.na(yi),

      !is.na(vi),

      !is.na(sei),

      !is.na(studyid),

      !is.na(effectid),

      is.finite(.data[[moderator]]),

      is.finite(yi),

      is.finite(vi),

      is.finite(sei),

      vi > 0,

      sei > 0

    )



  # ==========================================================
  # 8. 有效数据情况
  # ==========================================================

  n_effects <- nrow(df)

  n_unique <-
    length(
      unique(
        df[[moderator]]
      )
    )

  n_studies <-
    length(
      unique(
        df$studyid
      )
    )

  n_effectids <-
    length(
      unique(
        df$effectid
      )
    )


  cat(

    "\n",
    "================ DATA USED =================\n",

    "Moderator: ", moderator, "\n",

    "有效 effect sizes: ", n_effects, "\n",

    "不同 ", moderator, " 取值: ", n_unique, "\n",

    "Studies: ", n_studies, "\n",

    "Effect IDs: ", n_effectids, "\n",

    "============================================\n",

    sep = ""

  )



  # ==========================================================
  # 9. 数据数量检查
  # ==========================================================

  if (n_effects == 0) {

    stop(
      paste0(
        moderator,
        " 没有可以用于模型分析的数据。"
      )
    )

  }


  # 少量数据只警告，不再直接停止
  if (n_effects < 5) {

    warning(
      paste0(
        moderator,
        " 的有效 effect sizes 少于 5 个，请谨慎解释结果。"
      )
    )

  }



  # ==========================================================
  # 10. 不同取值数量检查
  # ==========================================================

  if (
    model == "linear" &&
    n_unique < 2
  ) {

    stop(
      paste0(
        moderator,
        " 至少需要 2 个不同取值才能拟合 Linear 模型。"
      )
    )

  }


  if (
    model == "quadratic" &&
    n_unique < 3
  ) {

    stop(
      paste0(
        moderator,
        " 至少需要 3 个不同取值才能拟合 Quadratic 模型。"
      )
    )

  }


  if (
    model == "cubic" &&
    n_unique < 4
  ) {

    stop(
      paste0(
        moderator,
        " 至少需要 4 个不同取值才能拟合 Cubic 模型。"
      )
    )

  }


  if (
    model == "rcs" &&
    n_unique < 4
  ) {

    stop(
      paste0(
        moderator,
        " 不同取值过少，无法拟合 3-knot RCS。"
      )
    )

  }



  # ==========================================================
  # 11. Standardization
  # ==========================================================

  x_mean <- mean(
    df[[moderator]],
    na.rm = TRUE
  )


  x_sd <- sd(
    df[[moderator]],
    na.rm = TRUE
  )


  if (
    !is.finite(x_sd) ||
    x_sd == 0
  ) {

    stop(
      paste0(
        moderator,
        " 没有足够变异，无法进行 Meta-regression。"
      )
    )

  }



  # ==========================================================
  # 12. 自动建立标准化变量
  #
  # Age -> Age_z
  # BMI -> BMI_z
  # Duration -> Duration_z
  # ==========================================================

  moderator_z_name <-
    paste0(
      moderator,
      "_z"
    )


  df[[moderator_z_name]] <-

    (
      df[[moderator]] -
        x_mean
    ) /

    x_sd


  # Bubble plot weight
  df$plot_weight <-
    1 / df$vi



  # ==========================================================
  # 13. LINEAR
  #
  # y = b0 + b1*x
  # ==========================================================

  if (model == "linear") {

    model_formula <- as.formula(

      paste0(

        "yi | se(sei) ~ ",

        "`",
        moderator_z_name,
        "` + ",

        "(1 | studyid) + ",

        "(1 | effectid)"

      )

    )

  }



  # ==========================================================
  # 14. QUADRATIC
  #
  # y = b0 + b1*x + b2*x²
  # ==========================================================

  if (model == "quadratic") {

    model_formula <- as.formula(

      paste0(

        "yi | se(sei) ~ ",

        "`",
        moderator_z_name,
        "` + ",

        "I(`",
        moderator_z_name,
        "`^2) + ",

        "(1 | studyid) + ",

        "(1 | effectid)"

      )

    )

  }



  # ==========================================================
  # 15. CUBIC
  #
  # y = b0 + b1*x + b2*x² + b3*x³
  # ==========================================================

  if (model == "cubic") {

    model_formula <- as.formula(

      paste0(

        "yi | se(sei) ~ ",

        "`",
        moderator_z_name,
        "` + ",

        "I(`",
        moderator_z_name,
        "`^2) + ",

        "I(`",
        moderator_z_name,
        "`^3) + ",

        "(1 | studyid) + ",

        "(1 | effectid)"

      )

    )

  }



  # ==========================================================
  # 16. 3-KNOT RESTRICTED CUBIC SPLINE
  #
  # knots:
  #
  # 10%
  # 50%
  # 90%
  # ==========================================================

  if (model == "rcs") {


    knots_raw <- quantile(

      df[[moderator]],

      probs = c(
        0.10,
        0.50,
        0.90
      ),

      na.rm = TRUE

    )


    if (length(unique(knots_raw)) < 3) {

      stop(

        paste0(

          moderator,

          " 的 10%、50%、90% 分位点无法形成三个不同节点。"

        )

      )

    }


    # 原始尺度 knots
    k1 <- unname(
      knots_raw[1]
    )

    k2 <- unname(
      knots_raw[2]
    )

    k3 <- unname(
      knots_raw[3]
    )


    # 标准化 knots
    k1_z <-
      (k1 - x_mean) /
      x_sd

    k2_z <-
      (k2 - x_mean) /
      x_sd

    k3_z <-
      (k3 - x_mean) /
      x_sd


    model_formula <- as.formula(

      paste0(

        "yi | se(sei) ~ ",

        "splines::ns(",

        "`",
        moderator_z_name,
        "`, ",

        "knots = ",

        format(
          k2_z,
          scientific = FALSE,
          digits = 15
        ),

        ", Boundary.knots = c(",

        format(
          k1_z,
          scientific = FALSE,
          digits = 15
        ),

        ", ",

        format(
          k3_z,
          scientific = FALSE,
          digits = 15
        ),

        ")) + ",

        "(1 | studyid) + ",

        "(1 | effectid)"

      )

    )

  }



  # ==========================================================
  # 17. 显示实际模型公式
  # ==========================================================

  cat(
    "\n模型公式：\n"
  )

  print(
    model_formula
  )



  # ==========================================================
  # 18. Bayesian model
  # ==========================================================

  cat(

    "\n正在拟合：",

    moderator,

    " - ",

    model,

    "\n",

    sep = ""

  )


  fit <- brm(

    formula =
      model_formula,

    data =
      df,

    family =
      gaussian(),


    # --------------------------------------------------------
    # Priors
    # --------------------------------------------------------

    prior = c(

      prior(
        normal(0, 2),
        class = "Intercept"
      ),

      prior(
        normal(0, 1),
        class = "b"
      ),

      prior(
        student_t(3, 0, 1),
        class = "sd"
      )

    ),


    # --------------------------------------------------------
    # MCMC
    # --------------------------------------------------------

    chains = 4,

    iter = 4000,

    warmup = 1000,

    cores = 4,

    seed = 1234,


    control = list(

      adapt_delta = 0.97,

      max_treedepth = 12

    ),


    # LOO moment matching
    save_pars =
      save_pars(
        all = TRUE
      ),


    refresh = 0

  )



  # ==========================================================
  # 19. Prediction sequence
  # ==========================================================

  xs <- seq(

    from =
      min(
        df[[moderator]],
        na.rm = TRUE
      ),

    to =
      max(
        df[[moderator]],
        na.rm = TRUE
      ),

    length.out = 300

  )



  # ==========================================================
  # 20. Prediction data
  # ==========================================================

  newdata <- data.frame(

    x_standardized =
      (xs - x_mean) /
      x_sd,

    sei =
      median(
        df$sei,
        na.rm = TRUE
      )

  )


  names(newdata)[1] <-
    moderator_z_name



  # ==========================================================
  # 21. Posterior expected prediction
  #
  # re_formula = NA:
  # 只预测总体（population-level）趋势，不加入具体 study/effect 随机效应
  # ==========================================================

  pred <- posterior_epred(

    fit,

    newdata = newdata,

    re_formula = NA

  )


  # 防御性检查：posterior_epred 应返回
  # posterior draws × 300 个预测点的矩阵
  if (is.null(pred) || length(pred) == 0) {

    stop(
      paste0(
        "posterior_epred() 没有生成预测结果：",
        moderator,
        " - ",
        model
      )
    )

  }


  # ==========================================================
  # 22. Posterior median + 95% / 80% / 50% CrI
  #
  # ★ 保留 Lower / Upper 两列，兼容你原来后续代码：
  #   Lower = Lower95
  #   Upper = Upper95
  # ==========================================================

  pred_df <- data.frame(

    x = xs,

    Estimate =
      apply(
        pred,
        2,
        median
      ),

    Lower95 =
      apply(
        pred,
        2,
        quantile,
        probs = 0.025
      ),

    Upper95 =
      apply(
        pred,
        2,
        quantile,
        probs = 0.975
      ),

    Lower80 =
      apply(
        pred,
        2,
        quantile,
        probs = 0.10
      ),

    Upper80 =
      apply(
        pred,
        2,
        quantile,
        probs = 0.90
      ),

    Lower50 =
      apply(
        pred,
        2,
        quantile,
        probs = 0.25
      ),

    Upper50 =
      apply(
        pred,
        2,
        quantile,
        probs = 0.75
      )

  )


  # 与旧版列名兼容
  pred_df$Lower <- pred_df$Lower95
  pred_df$Upper <- pred_df$Upper95



  # ==========================================================
  # 22A. 自动判断要标最低点还是最高点
  #
  # negative SMD / Hedges’ g:
  #   reference_value < 0 -> 默认找 minimum
  #
  # positive-benefit outcomes:
  #   reference_value > 0 -> 默认找 maximum
  # ==========================================================

  direction_used <- extreme_direction

  if (direction_used == "auto") {

    if (reference_value < 0) {

      direction_used <- "min"

    } else if (reference_value > 0) {

      direction_used <- "max"

    } else {

      # reference_value = 0 时，自动选择离 0 更远的一侧
      if (
        abs(min(pred_df$Estimate, na.rm = TRUE)) >=
        abs(max(pred_df$Estimate, na.rm = TRUE))
      ) {
        direction_used <- "min"
      } else {
        direction_used <- "max"
      }

    }

  }



  # ==========================================================
  # 22B. 求曲线与某条水平线的交点
  #
  # 用相邻网格点做线性插值，因此不会只返回“最接近的格点”
  # ==========================================================

  find_crossings <- function(
      x,
      y,
      target
  ) {

    ok <-
      is.finite(x) &
      is.finite(y)

    x <- x[ok]
    y <- y[ok]

    if (length(x) < 2) {
      return(numeric(0))
    }


    d <- y - target

    # 恰好落在线上的点
    exact_idx <-
      which(
        abs(d) <
        sqrt(.Machine$double.eps)
      )


    # 相邻点跨过 target
    cross_idx <-
      which(
        d[-length(d)] *
        d[-1] < 0
      )


    out <- numeric(0)


    if (length(exact_idx) > 0) {

      out <-
        c(
          out,
          x[exact_idx]
        )

    }


    if (length(cross_idx) > 0) {

      for (ii in cross_idx) {

        x0 <-
          x[ii] +
          (
            target - y[ii]
          ) *
          (
            x[ii + 1] - x[ii]
          ) /
          (
            y[ii + 1] - y[ii]
          )

        out <-
          c(
            out,
            x0
          )

      }

    }


    # 防止同一个交点因为离散网格重复出现
    out <-
      sort(
        unique(
          round(
            out,
            10
          )
        )
      )


    out

  }



  # ==========================================================
  # 22C. 交点筛选
  #
  # ★ 这里只处理“95% CrI 上限 Upper95”与参考线的交点。
  #
  # 线性模型的 pointwise 95% CrI 上限可能因为 posterior quantile
  # 在有限 MCMC draws 下出现轻微波动，从而在同一条水平线上产生
  # 多个非常接近、甚至往返穿越的交点。
  #
  # 对 Linear：每条参考线只保留 1 个“稳定阈值交点”：
  #   - 若拟合均值随 x 下降，保留最右侧交点；
  #   - 若拟合均值随 x 上升，保留最左侧交点。
  # 这样 Linear 最多只有 2 条交点竖线（0 与 -0.2 各 1 条）。
  #
  # 对 Quadratic / Cubic / RCS：保留真实存在的多个交点，
  # 但仍限制最多显示 4 个，避免极端情况下标签挤在一起。
  # ==========================================================

  select_crossings <- function(
      x_cross,
      model_name,
      pred_data,
      max_n = 4
  ) {

    x_cross <- sort(unique(x_cross[is.finite(x_cross)]))

    if (length(x_cross) == 0) {
      return(numeric(0))
    }

    # --------------------------------------------------------
    # Linear：每条水平线只保留一个稳定交点
    # --------------------------------------------------------
    if (identical(model_name, "linear")) {

      slope_fit <- stats::lm(
        Estimate ~ x,
        data = pred_data
      )

      slope_value <- unname(stats::coef(slope_fit)["x"])

      if (is.finite(slope_value) && slope_value < 0) {
        return(max(x_cross))
      }

      if (is.finite(slope_value) && slope_value > 0) {
        return(min(x_cross))
      }

      # 极少数斜率≈0的情况：取最靠近预测范围中心的交点
      x_mid <- mean(range(pred_data$x, na.rm = TRUE))
      return(x_cross[which.min(abs(x_cross - x_mid))])
    }

    # --------------------------------------------------------
    # 非线性：保留真实交点，但最多 4 个
    # --------------------------------------------------------
    if (length(x_cross) <= max_n) {
      return(x_cross)
    }

    c(
      x_cross[1:2],
      tail(x_cross, 2)
    )
  }



  # ==========================================================
  # 22D. 在任意 x 位置读取：
  #
  # Estimate
  # 95% CrI
  # 80% CrI
  # 50% CrI
  # ==========================================================

  summarize_x <- function(
      x_values,
      point_type
  ) {

    if (length(x_values) == 0) {

      return(
        data.frame(
          Type = character(0),
          x = numeric(0),
          Estimate = numeric(0),
          Lower95 = numeric(0),
          Upper95 = numeric(0),
          Lower80 = numeric(0),
          Upper80 = numeric(0),
          Lower50 = numeric(0),
          Upper50 = numeric(0)
        )
      )

    }


    data.frame(

      Type =
        rep(
          point_type,
          length(x_values)
        ),

      x =
        x_values,

      Estimate =
        stats::approx(
          pred_df$x,
          pred_df$Estimate,
          xout = x_values,
          rule = 2
        )$y,

      Lower95 =
        stats::approx(
          pred_df$x,
          pred_df$Lower95,
          xout = x_values,
          rule = 2
        )$y,

      Upper95 =
        stats::approx(
          pred_df$x,
          pred_df$Upper95,
          xout = x_values,
          rule = 2
        )$y,

      Lower80 =
        stats::approx(
          pred_df$x,
          pred_df$Lower80,
          xout = x_values,
          rule = 2
        )$y,

      Upper80 =
        stats::approx(
          pred_df$x,
          pred_df$Upper80,
          xout = x_values,
          rule = 2
        )$y,

      Lower50 =
        stats::approx(
          pred_df$x,
          pred_df$Lower50,
          xout = x_values,
          rule = 2
        )$y,

      Upper50 =
        stats::approx(
          pred_df$x,
          pred_df$Upper50,
          xout = x_values,
          rule = 2
        )$y

    )

  }



  # ==========================================================
  # 22F. 95% CrI 上限与两条参考线的交点
  #
  # ★★★ 固定只使用最外层 95% CrI 的上限边缘 Upper95 ★★★
  #   1) Upper95 与 Hedges’ g = -0.2 相交
  #   2) Upper95 与 Hedges’ g = 0 相交
  #
  # 严禁用 Lower95、Upper80、Lower80、Upper50、Lower50 求交点。
  # 图中的 80% / 50% CrI 只作为阴影展示，不参与任何交点计算。
  # ==========================================================

  null_boundary_col <- "Upper95"


  null_cri_crossing_x <-
    find_crossings(
      pred_df$x,
      pred_df[[null_boundary_col]],
      reference_value
    )

  null_cri_crossing_x <-
    select_crossings(
      x_cross = null_cri_crossing_x,
      model_name = model,
      pred_data = pred_df
    )

  null_cri_crossings <-
    summarize_x(
      null_cri_crossing_x,
      "95% CrI x Hedges’ g = -0.2 line"
    )


  # ----------------------------------------------------------
  # 第二条参考线：Hedges’ g = 0
  # 与 Hedges’ g = -0.2 使用完全相同的边界列和交点算法
  # ----------------------------------------------------------

  secondary_cri_crossing_x <-
    find_crossings(
      pred_df$x,
      pred_df[[null_boundary_col]],
      secondary_reference_value
    )

  secondary_cri_crossing_x <-
    select_crossings(
      x_cross = secondary_cri_crossing_x,
      model_name = model,
      pred_data = pred_df
    )

  secondary_cri_crossings <-
    summarize_x(
      secondary_cri_crossing_x,
      "95% CrI x Hedges’ g = 0 line"
    )



  # ==========================================================
  # 22G. 自动识别观测范围内部的真正峰值 / 谷值
  #
  # ★ 重要修正：
  # 之前直接对 posterior median 曲线逐点求斜率，
  # 在峰顶附近会因为非常小的数值波动产生很多“假转折点”，
  # 所以同一个峰被画成很多条红色竖线。
  #
  # 现在改为：
  #
  #   Quadratic -> 对预测中位数重新拟合二次多项式，
  #                导数只有一个根，所以最多只画 1 条极值线；
  #
  #   Cubic     -> 对预测中位数重新拟合三次多项式，
  #                解一阶导数（二次方程），最多 2 个内部极值；
  #
  #   RCS       -> 对预测中位数作平滑后找导数变号点，
  #                并把彼此非常接近的候选点合并，
  #                避免同一个峰/谷重复画很多条线。
  #
  # 所有最终极值都必须严格位于观测范围内部。
  # ==========================================================

  extreme_point <- data.frame()


  # ----------------------------------------------------------
  # 工具函数：把 x 转成带 Hedges’ g / CrI 的一行
  # ----------------------------------------------------------

  make_turning_row <- function(
      x_turn,
      turn_type
  ) {

    one_turn <-
      summarize_x(
        x_values = x_turn,
        point_type = turn_type
      )

    one_turn$Direction <-
      ifelse(
        turn_type == "Local maximum",
        "max",
        "min"
      )

    one_turn$At_boundary <- FALSE

    one_turn

  }


  # ----------------------------------------------------------
  # 只处理非线性模型
  # ----------------------------------------------------------

  if (
    show_extreme == TRUE &&
    model %in% c(
      "quadratic",
      "cubic",
      "rcs"
    )
  ) {

    x_min <- min(pred_df$x, na.rm = TRUE)
    x_max <- max(pred_df$x, na.rm = TRUE)
    x_rng <- x_max - x_min

    boundary_eps <-
      max(
        x_rng * 1e-6,
        .Machine$double.eps
      )


    # ========================================================
    # A. QUADRATIC
    #    y = a + b*x + c*x^2
    #    dy/dx = b + 2*c*x
    #    x* = -b/(2c)
    #
    # ★ 理论上最多只有 1 个极值，所以绝不会再出现一堆竖线
    # ========================================================

    if (model == "quadratic") {

      quad_fit <-
        stats::lm(
          Estimate ~ x + I(x^2),
          data = pred_df
        )

      cf <- stats::coef(quad_fit)

      b1 <- unname(cf["x"])
      b2 <- unname(cf["I(x^2)"])

      if (
        is.finite(b1) &&
        is.finite(b2) &&
        abs(b2) > 1e-12
      ) {

        x_turn <- -b1 / (2 * b2)

        if (
          is.finite(x_turn) &&
          x_turn > x_min + boundary_eps &&
          x_turn < x_max - boundary_eps
        ) {

          turn_type <-
            ifelse(
              b2 < 0,
              "Local maximum",
              "Local minimum"
            )

          extreme_point <-
            make_turning_row(
              x_turn = x_turn,
              turn_type = turn_type
            )

        }

      }

    }


    # ========================================================
    # B. CUBIC
    #    y = a + b*x + c*x^2 + d*x^3
    #    dy/dx = b + 2*c*x + 3*d*x^2
    #
    # ★ 最多两个内部极值
    # ========================================================

    if (model == "cubic") {

      cubic_fit <-
        stats::lm(
          Estimate ~ x + I(x^2) + I(x^3),
          data = pred_df
        )

      cf <- stats::coef(cubic_fit)

      b1 <- unname(cf["x"])
      b2 <- unname(cf["I(x^2)"])
      b3 <- unname(cf["I(x^3)"])


      roots <- numeric(0)

      if (
        is.finite(b1) &&
        is.finite(b2) &&
        is.finite(b3)
      ) {

        A <- 3 * b3
        B <- 2 * b2
        C <- b1

        if (abs(A) <= 1e-12) {

          # 退化成线性导数
          if (abs(B) > 1e-12) {
            roots <- -C / B
          }

        } else {

          disc <- B^2 - 4 * A * C

          if (is.finite(disc) && disc >= 0) {

            roots <-
              c(
                (-B - sqrt(disc)) / (2 * A),
                (-B + sqrt(disc)) / (2 * A)
              )

          }

        }

      }


      roots <-
        sort(
          unique(
            roots[
              is.finite(roots) &
              roots > x_min + boundary_eps &
              roots < x_max - boundary_eps
            ]
          )
        )


      if (length(roots) > 0) {

        out_list <- list()

        # 二阶导数：2*b2 + 6*b3*x
        for (rr in seq_along(roots)) {

          x_turn <- roots[rr]

          second_derivative <-
            2 * b2 +
            6 * b3 * x_turn

          turn_type <-
            ifelse(
              second_derivative < 0,
              "Local maximum",
              "Local minimum"
            )

          out_list[[length(out_list) + 1]] <-
            make_turning_row(
              x_turn = x_turn,
              turn_type = turn_type
            )

        }

        extreme_point <-
          do.call(
            rbind,
            out_list
          )

        rownames(extreme_point) <- NULL

      }

    }


    # ========================================================
    # C. RCS
    #
    # posterior median 可能有微小数值锯齿，
    # 所以先 smooth.spline，再用导数变号找真正转折点。
    # 最后对彼此很近的候选点做聚类，只保留一个代表点。
    # ========================================================

    if (model == "rcs") {

      smooth_fit <-
        stats::smooth.spline(
          x = pred_df$x,
          y = pred_df$Estimate,
          spar = 0.65
        )

      x_dense <-
        seq(
          x_min,
          x_max,
          length.out = 2000
        )

      deriv_dense <-
        stats::predict(
          smooth_fit,
          x = x_dense,
          deriv = 1
        )$y


      deriv_tol <-
        max(
          abs(deriv_dense),
          na.rm = TRUE
        ) * 1e-4

      if (
        !is.finite(deriv_tol) ||
        deriv_tol <= 0
      ) {
        deriv_tol <- 1e-10
      }


      deriv_sign <- sign(deriv_dense)

      deriv_sign[
        abs(deriv_dense) <= deriv_tol
      ] <- 0


      # 填补 0，避免峰顶平台造成重复变号
      if (length(deriv_sign) > 1) {

        for (ii in seq_along(deriv_sign)) {

          if (
            deriv_sign[ii] == 0 &&
            ii > 1
          ) {
            deriv_sign[ii] <- deriv_sign[ii - 1]
          }

        }

        for (ii in rev(seq_along(deriv_sign))) {

          if (
            deriv_sign[ii] == 0 &&
            ii < length(deriv_sign)
          ) {
            deriv_sign[ii] <- deriv_sign[ii + 1]
          }

        }

      }


      turn_idx <-
        which(
          deriv_sign[-length(deriv_sign)] *
          deriv_sign[-1] < 0
        )


      candidate_x <- numeric(0)
      candidate_type <- character(0)


      if (length(turn_idx) > 0) {

        for (jj in turn_idx) {

          # 两个 dense 点之间做线性插值得到导数=0的位置
          x1 <- x_dense[jj]
          x2 <- x_dense[jj + 1]

          d1 <- deriv_dense[jj]
          d2 <- deriv_dense[jj + 1]

          if (
            is.finite(d1) &&
            is.finite(d2) &&
            abs(d2 - d1) > 1e-14
          ) {

            x0 <-
              x1 -
              d1 * (x2 - x1) /
              (d2 - d1)

          } else {

            x0 <- (x1 + x2) / 2

          }


          if (
            x0 > x_min + boundary_eps &&
            x0 < x_max - boundary_eps
          ) {

            tp <-
              ifelse(
                deriv_sign[jj] > 0 &&
                deriv_sign[jj + 1] < 0,
                "Local maximum",
                "Local minimum"
              )

            candidate_x <-
              c(
                candidate_x,
                x0
              )

            candidate_type <-
              c(
                candidate_type,
                tp
              )

          }

        }

      }


      # ------------------------------------------------------
      # 把非常接近的候选转折点合并
      # 默认：距离小于整个 x 范围的 5% 视为同一个峰/谷
      # ------------------------------------------------------

      if (length(candidate_x) > 0) {

        ord <- order(candidate_x)

        candidate_x <- candidate_x[ord]
        candidate_type <- candidate_type[ord]

        merge_distance <-
          max(
            x_rng * 0.05,
            .Machine$double.eps
          )


        keep_x <- numeric(0)
        keep_type <- character(0)

        ii <- 1

        while (ii <= length(candidate_x)) {

          same_cluster <-
            which(
              abs(candidate_x - candidate_x[ii]) <=
              merge_distance
            )

          same_cluster <-
            same_cluster[
              same_cluster >= ii
            ]


          # 只合并连续邻近候选
          if (length(same_cluster) > 0) {

            cluster_idx <-
              same_cluster[
                seq_len(
                  which.max(
                    c(
                      diff(same_cluster) != 1,
                      TRUE
                    )
                  )
                )
              ]

          } else {

            cluster_idx <- ii

          }


          cluster_idx <-
            cluster_idx[
              cluster_idx <= length(candidate_x)
            ]


          # 同类型优先；取该小簇的平均 x
          cluster_type <-
            names(
              sort(
                table(
                  candidate_type[cluster_idx]
                ),
                decreasing = TRUE
              )
            )[1]

          keep_x <-
            c(
              keep_x,
              mean(
                candidate_x[cluster_idx]
              )
            )

          keep_type <-
            c(
              keep_type,
              cluster_type
            )

          ii <- max(cluster_idx) + 1

        }


        out_list <- list()

        for (jj in seq_along(keep_x)) {

          out_list[[length(out_list) + 1]] <-
            make_turning_row(
              x_turn = keep_x[jj],
              turn_type = keep_type[jj]
            )

        }

        if (length(out_list) > 0) {

          extreme_point <-
            do.call(
              rbind,
              out_list
            )

          extreme_point <-
            extreme_point[
              order(extreme_point$x),
              ,
              drop = FALSE
            ]

          rownames(extreme_point) <- NULL

        }

      }

    }

  }



  # ==========================================================
  # 22H. Console output：把关键点直接打印出来
  # ==========================================================

  cat(
    "\n",
    "================ SPECIAL POINTS ================\n",
    "Primary reference line: Hedges’ g = ",
    reference_value,
    "\n",
    "Secondary reference line: Hedges’ g = ",
    secondary_reference_value,
    "\n",
    "Extremum direction: ",
    direction_used,
    "\n",
    sep = ""
  )


  if (nrow(null_cri_crossings) > 0) {

    cat(
      "\n95% CrI intersections with Hedges’ g = -0.2:\n"
    )

    print(
      null_cri_crossings[
        ,
        c(
          "x",
          "Estimate",
          "Lower95",
          "Upper95"
        )
      ]
    )

  } else {

    cat(
      "\nNo 95% CrI boundary intersection with Hedges’ g = -0.2 inside the observed moderator range.\n"
    )

  }


  if (nrow(secondary_cri_crossings) > 0) {

    cat(
      "\n95% CrI intersections with Hedges’ g = 0:\n"
    )

    print(
      secondary_cri_crossings[
        ,
        c(
          "x",
          "Estimate",
          "Lower95",
          "Upper95"
        )
      ]
    )

  } else {

    cat(
      "\nNo 95% CrI boundary intersection with Hedges’ g = 0 inside the observed moderator range.\n"
    )

  }


  if (nrow(extreme_point) > 0) {

    cat(
      "\nObserved-range extremum:\n"
    )

    print(
      extreme_point[
        ,
        c(
          "x",
          "Estimate",
          "Lower95",
          "Upper95"
        )
      ]
    )

  }


  cat(
    "================================================\n"
  )



  # ==========================================================
  # 23. Plot data
  # ==========================================================

  plot_df <- data.frame(

    x =
      df[[moderator]],

    yi =
      df$yi,

    vi =
      df$vi,

    plot_weight =
      df$plot_weight

  )



  # ==========================================================
  # 24. X label
  # ==========================================================

  if (is.null(xlab)) {

    xlab <- moderator

  }



  # ==========================================================
  # 25. Bayesian fitted plot
  #
  # ★ 新版：
  #   1) 95% / 80% / 50% CrI 三层阴影
  #   2) 双参考线：Hedges’ g = -0.2 与 Hedges’ g = 0
  #   3) 95% CrI 与参考线（默认 -2）的交点竖线 + 数值
  #   4) Quadratic / Cubic / RCS 最低点或最高点竖线 + 数值
  # ==========================================================


  # ----------------------------------------------------------
  # 自动格式化 x
  # ----------------------------------------------------------

  x_abs_max <-
    max(
      abs(pred_df$x),
      na.rm = TRUE
    )


  format_x_value <- function(x) {

    if (x_abs_max >= 100) {

      format(
        round(
          x,
          0
        ),
        trim = TRUE,
        scientific = FALSE
      )

    } else if (x_abs_max >= 10) {

      format(
        round(
          x,
          1
        ),
        trim = TRUE,
        scientific = FALSE
      )

    } else {

      format(
        round(
          x,
          2
        ),
        trim = TRUE,
        scientific = FALSE
      )

    }

  }



  # ----------------------------------------------------------
  # 为注释预留纵向空间
  # ----------------------------------------------------------

  curve_y_min <-
    min(
      c(
        pred_df$Lower95,
        reference_value,
        secondary_reference_value
      ),
      na.rm = TRUE
    )


  curve_y_max <-
    max(
      c(
        pred_df$Upper95,
        reference_value,
        secondary_reference_value
      ),
      na.rm = TRUE
    )


  curve_y_span <-
    curve_y_max -
    curve_y_min


  if (
    !is.finite(curve_y_span) ||
    curve_y_span <= 0
  ) {
    curve_y_span <- 1
  }


  x_range <-
    range(
      pred_df$x,
      na.rm = TRUE
    )


  x_span <-
    diff(
      x_range
    )


  if (
    !is.finite(x_span) ||
    x_span <= 0
  ) {
    x_span <- 1
  }



  # ----------------------------------------------------------
  # 简洁型关键位置标注
  #
  # ★ 不再使用方框标签
  # ★ 不再写 Predicted minimum / Predicted maximum / crossing
  # ★ 统一改成示例图样式：
  #
  #   370
  #   Hedges’ g = -0.24, 95% CrI: -0.50 to 0.01
  #
  # 竖线仍然保留，但曲线上不再画特殊圆点。
  # ----------------------------------------------------------

  # 用真实 95% CrI 范围决定文字位置。
  annotation_y_min <-
    min(
      pred_df$Lower95,
      na.rm = TRUE
    )

  annotation_y_max <-
    max(
      pred_df$Upper95,
      na.rm = TRUE
    )

  annotation_y_span <-
    annotation_y_max -
    annotation_y_min

  if (
    !is.finite(annotation_y_span) ||
    annotation_y_span <= 0
  ) {
    annotation_y_span <- 1
  }


  # ----------------------------------------------------------
  # 95% CrI 与参考线 Hedges’ g = reference_value 的边界交点
  # ----------------------------------------------------------

  if (nrow(null_cri_crossings) > 0) {

    null_cri_crossings$Label <-
      paste0(
        vapply(
          null_cri_crossings$x,
          format_x_value,
          character(1)
        ),
        "\nHedges’ g = ",
        sprintf(
          "%.2f",
          null_cri_crossings$Estimate
        ),
        ", 95% CrI: ",
        sprintf(
          "%.2f",
          null_cri_crossings$Lower95
        ),
        " to ",
        sprintf(
          "%.2f",
          null_cri_crossings$Upper95
        )
      )

    # 左右交点标签放在图的上半部分。
    # ★ 黑色交点标签放上面，并按高度错开，避免与底部红色极值标签重叠。
    null_cri_crossings$Label_y <-
      annotation_y_max -
      (
        0.080 +
        0.080 *
        (
          seq_len(nrow(null_cri_crossings)) - 1
        )
      ) *
      annotation_y_span

  }


  # ----------------------------------------------------------
  # Hedges’ g = 0 的 95% CrI 边界交点标签
  # 与 -0.2 完全相同的内容格式，仅纵向错开避免重叠
  # ----------------------------------------------------------

  if (nrow(secondary_cri_crossings) > 0) {

    secondary_cri_crossings$Label <-
      paste0(
        vapply(
          secondary_cri_crossings$x,
          format_x_value,
          character(1)
        ),
        "\nHedges’ g = ",
        sprintf(
          "%.2f",
          secondary_cri_crossings$Estimate
        ),
        ", 95% CrI: ",
        sprintf(
          "%.2f",
          secondary_cri_crossings$Lower95
        ),
        " to ",
        sprintf(
          "%.2f",
          secondary_cri_crossings$Upper95
        )
      )

    secondary_cri_crossings$Label_y <-
      annotation_y_max -
      (
        0.360 +
        0.080 *
        (
          seq_len(nrow(secondary_cri_crossings)) - 1
        )
      ) *
      annotation_y_span

  }


  # ----------------------------------------------------------
  # Quadratic / Cubic / RCS：观测范围内部峰值 / 谷值标签
  #
  # 图上写法完全按你要的形式：
  #
  #        3.7
  # Hedges’ g=-3.31, 95% CrI: -4.02 to -2.10
  #
  # 不写 Predicted maximum/minimum，
  # 不加圆点，不加方框。
  # ----------------------------------------------------------

  if (nrow(extreme_point) > 0) {

    extreme_point$Label <-
      paste0(
        vapply(
          extreme_point$x,
          format_x_value,
          character(1)
        ),
        "\nHedges’ g=",
        sprintf(
          "%.2f",
          extreme_point$Estimate
        ),
        ", 95% CrI: ",
        sprintf(
          "%.2f",
          extreme_point$Lower95
        ),
        " to ",
        sprintf(
          "%.2f",
          extreme_point$Upper95
        )
      )


    # 放在图的底部，竖线正下方。
    # ★ 红色极值标签固定放在下半部分，并按高度错开，避免与上方黑色交点标签重叠。
    extreme_point$Label_y <-
      annotation_y_min +
      (
        0.025 +
        0.060 *
        (
          seq_len(nrow(extreme_point)) - 1
        )
      ) *
      annotation_y_span

  }



  # ==========================================================
  # Base plot
  # ==========================================================

  p <- ggplot() +


    # --------------------------------------------------------
    # 95% Bayesian CrI
    # --------------------------------------------------------

    geom_ribbon(

      data =
        pred_df,

      aes(

        x = x,

        ymin = Lower95,

        ymax = Upper95,

        fill = "95% CrI"

      ),

      alpha =
        0.42

    ) +


    # --------------------------------------------------------
    # 80% Bayesian CrI
    # --------------------------------------------------------

    geom_ribbon(

      data =
        pred_df,

      aes(

        x = x,

        ymin = Lower80,

        ymax = Upper80,

        fill = "80% CrI"

      ),

      alpha =
        0.58

    ) +


    # --------------------------------------------------------
    # 50% Bayesian CrI
    # --------------------------------------------------------

    geom_ribbon(

      data =
        pred_df,

      aes(

        x = x,

        ymin = Lower50,

        ymax = Upper50,

        fill = "50% CrI"

      ),

      alpha =
        0.78

    ) +


    # --------------------------------------------------------
    # Bayesian fitted curve
    # --------------------------------------------------------

    geom_line(

      data =
        pred_df,

      aes(

        x = x,

        y = Estimate

      ),

      colour =
        "black",

      linewidth =
        1.35,

      lineend =
        "round"

    )



  # ----------------------------------------------------------
  # 可选：原始 effect-size 气泡点
  #
  # 默认 FALSE：完全不显示散点，更接近你的参考图。
  # ----------------------------------------------------------

  if (show_effect_points == TRUE) {

    p <- p +

      geom_point(

        data =
          plot_df,

        aes(

          x = x,

          y = yi,

          size = plot_weight

        ),

        shape =
          21,

        fill =
          "white",

        colour =
          "firebrick4",

        stroke =
          0.55,

        alpha =
          0.72

      )

  }



  # ==========================================================
  # 25A. 两条 Reference lines
  #   1) Hedges’ g = -0.2：暗砖红色
  #   2) Hedges’ g = 0：深灰色
  # ==========================================================

  if (show_null_line == TRUE) {

    p <- p +

      geom_hline(
        yintercept = reference_value,
        colour = "firebrick4",
        linewidth = 0.95,
        linetype = "dashed"
      ) +

      annotate(
        "text",
        x = x_range[2],
        y = reference_value,
        label = paste0(
          "Hedges’ g = ",
          format(reference_value, trim = TRUE, scientific = FALSE)
        ),
        hjust = 1,
        vjust = -0.55,
        colour = "firebrick4",
        size = 3.6,
        fontface = "bold"
      ) +

      geom_hline(
        yintercept = secondary_reference_value,
        colour = "grey25",
        linewidth = 0.90,
        linetype = "dashed"
      ) +

      annotate(
        "text",
        x = x_range[2],
        y = secondary_reference_value,
        label = paste0(
          "Hedges’ g = ",
          format(secondary_reference_value, trim = TRUE, scientific = FALSE)
        ),
        hjust = 1,
        vjust = -0.55,
        colour = "grey20",
        size = 3.6,
        fontface = "bold"
      )

  }



  # ==========================================================
  # 25C. 95% CrI 与参考线（默认 Hedges’ g=-0.2）的边界交点
  #
  # 竖线 + 简洁文字（无方框）
  # ==========================================================

  if (
    show_null_cri_crossings == TRUE &&
    nrow(null_cri_crossings) > 0
  ) {

    p <- p +

      geom_vline(

        data =
          null_cri_crossings,

        aes(
          xintercept = x
        ),

        colour =
          "grey35",

        linewidth =
          0.70,

        linetype =
          "dashed"

      ) +

      bayes_key_label_layer(
        data = null_cri_crossings,
        colour = "black"
      )

  }

  # ==========================================================
  # 25D. 95% CrI 与 Hedges’ g = 0 的边界交点
  # 与 -0.2 参考线使用相同逻辑
  # ==========================================================

  if (
    show_null_cri_crossings == TRUE &&
    nrow(secondary_cri_crossings) > 0
  ) {

    p <- p +

      geom_vline(
        data = secondary_cri_crossings,
        aes(xintercept = x),
        colour = "grey55",
        linewidth = 0.70,
        linetype = "dashed"
      ) +

      bayes_key_label_layer(
        data = secondary_cri_crossings,
        colour = "black"
      )

  }




  # ==========================================================
  # 25F. Quadratic / Cubic / RCS：显示观测范围内部所有峰值 + 所有谷值
  #
  # 红色竖线 + 底部居中文字（无圆点、无方框）
  # 文字格式仿照你的参考图：
  #   x值
  #   Hedges’ g = ..., 95% CrI: ... to ...
  # ==========================================================

  if (
    show_extreme == TRUE &&
    nrow(extreme_point) > 0
  ) {

    p <- p +

      geom_vline(

        data =
          extreme_point,

        aes(
          xintercept = x
        ),

        colour =
          "#D73027",

        linewidth =
          0.85,

        linetype =
          "dashed"

      ) +

      bayes_key_label_layer(
        data = extreme_point,
        colour = "#8B1A1A"
      )

  }



  # ==========================================================
  # 26. RCS 才画 knots
  #
  # knots 用浅灰色点线，避免和“极值/交点”竖线混淆
  # ==========================================================

  if (
    model == "rcs" &&
    show_knots == TRUE
  ) {

    p <- p +

      geom_vline(

        xintercept = c(

          k1,

          k2,

          k3

        ),

        colour =
          "grey62",

        linewidth =
          0.55,

        linetype =
          "dotted"

      )

  }



  # ==========================================================
  # 27. Figure style
  # ==========================================================

  p <- p +

    # --------------------------------------------------------
    # 多层 Bayesian credible intervals
    # --------------------------------------------------------

    scale_fill_manual(

      name =
        "Credible interval",

      values =
        c(

          "95% CrI" =
            "#E8E6F3",

          "80% CrI" =
            "#B7B4D9",

          "50% CrI" =
            "#6B63A7"

        ),

      breaks =
        c(
          "95% CrI",
          "80% CrI",
          "50% CrI"
        )

    ) +

    scale_size_continuous(

      range =
        c(
          2.3,
          6.5
        ),

      guide =
        "none"

    ) +

    # ★ 左右额外留白，避免最靠近边界的长注释被挤压/裁切
    scale_x_continuous(
      expand = expansion(
        mult = c(0.06, 0.06)
      )
    ) +

    labs(

      x =
        xlab,

      y =
        ylab

    ) +

    # 允许底部标签伸到绘图区外，模仿你给的文章图
    coord_cartesian(
      clip = "off"
    ) +

    theme_classic(
      base_size = 15
    ) +

    theme(

      axis.title.x =
        element_text(

          size = 17,

          face = "plain",

          margin =
            margin(
              t = 10
            )

        ),

      axis.title.y =
        element_text(

          size = 17,

          face = "plain",

          margin =
            margin(
              r = 8
            )

        ),

      axis.text =
        element_text(

          size = 13,

          colour = "grey25"

        ),

      axis.line =
        element_line(

          linewidth = 0.9,

          colour = "black"

        ),

      axis.ticks =
        element_line(
          linewidth = 0.7
        ),

      legend.position =
        "right",

      legend.title =
        element_text(
          size = 12.5
        ),

      legend.text =
        element_text(
          size = 11
        ),

      legend.key.height =
        grid::unit(
          0.55,
          "cm"
        ),

      plot.margin =
        margin(
          16,
          26,
          72,
          18
        )

    )



  # ==========================================================
  # 28. Show
  # ==========================================================

  print(p)



  # ==========================================================
  # 29. Filename
  # ==========================================================

  if (is.null(filename)) {

    filename <- paste0(

      "Bayesian_",

      moderator,

      "_",

      model,

      "_MetaRegression.png"

    )

  }



  # ==========================================================
  # 30. Save 600-dpi
  # ==========================================================

  if (save_plot == TRUE) {

    ggsave(

      filename =
        filename,

      plot =
        p,

      # ★ 由函数参数控制输出尺寸；默认 13 × 8 英寸
      width =
        plot_width,

      height =
        plot_height,

      units =
        "in",

      dpi =
        600,

      bg =
        "white"

    )

  }



  # ==========================================================
  # 31. Return
  # ==========================================================

  result <- list(

    model =
      fit,

    predictions =
      pred_df,

    plot =
      p,

    moderator =
      moderator,

    model_type =
      model,

    data_used =
      df,

    formula =
      model_formula,

    n_effects =
      n_effects,

    n_studies =
      n_studies,

    n_unique =
      n_unique,

    extreme_direction =
      direction_used,

    reference_value =
      reference_value,

    secondary_reference_value =
      secondary_reference_value,

    null_cri_crossings =
      null_cri_crossings,

    secondary_cri_crossings =
      secondary_cri_crossings,

    extreme_point =
      extreme_point

  )


  # RCS knots
  if (model == "rcs") {

    result$knots <- c(

      knot1 = k1,

      knot2 = k2,

      knot3 = k3

    )

  }


  invisible(
    result
  )

}





# ============================================================
# PART 2
#
# 一键跑四种 Bayesian 模型
#
# ★★★★★ 这一部分以后也不要修改 ★★★★★
# ============================================================

run_four_models <- function(

    data,

    moderator,

    xlab = NULL,

    ylab = "SMD (Hedges’ g)",

    save_plot = TRUE,

    save_results = TRUE,

    moment_match = FALSE,

    # ★ 第一条水平参考线：Hedges’ g = -0.2
    reference_value = -0.2,

    # ★ 第二条水平参考线：Hedges’ g = 0
    secondary_reference_value = 0,

    # ★ 图形开关（两条参考线共用）
    show_null_line = TRUE,
    show_null_cri_crossings = TRUE,
    # ★ TRUE：仅 Quadratic / Cubic / RCS 显示峰值/谷值；Linear 不显示极值
    show_extreme = TRUE,

    # ★ 只标出观测范围之内的峰值/谷值
    #   TRUE  = 只有极值位于预测范围内部时才画竖线和文字
    #   FALSE = 即使极值在范围边界也照样标出
    show_extreme_inside_only = TRUE,

    # ★ 是否显示原始 effect-size 气泡点
    #   默认 FALSE：与参考图一致，不显示散点
    show_effect_points = FALSE,

    # ★ "auto" / "min" / "max"
    extreme_direction = "auto"

) {


  # ==========================================================
  # 1. Start
  # ==========================================================

  cat(

    "\n\n",

    "============================================================\n",

    " BAYESIAN META-REGRESSION\n",

    " Moderator: ",
    moderator,
    "\n",

    "============================================================\n",

    sep = ""

  )



  # ==========================================================
  # 2. Linear
  # ==========================================================

  cat(

    "\n",

    "############################################################\n",

    "# 1. LINEAR MODEL\n",

    "############################################################\n"

  )


  linear <- bayes_meta_plot(

    data =
      data,

    moderator =
      moderator,

    model =
      "linear",

    xlab =
      xlab,

    ylab =
      ylab,

    save_plot =
      save_plot,

    reference_value =
      reference_value,

    secondary_reference_value =
      secondary_reference_value,

    show_null_line =
      show_null_line,

    show_null_cri_crossings =
      show_null_cri_crossings,

    show_extreme =
      show_extreme,

    show_extreme_inside_only =
      show_extreme_inside_only,

    show_effect_points =
      show_effect_points,

    extreme_direction =
      extreme_direction

  )



  # ==========================================================
  # 3. Quadratic
  # ==========================================================

  cat(

    "\n",

    "############################################################\n",

    "# 2. QUADRATIC POLYNOMIAL MODEL\n",

    "############################################################\n"

  )


  quadratic <- bayes_meta_plot(

    data =
      data,

    moderator =
      moderator,

    model =
      "quadratic",

    xlab =
      xlab,

    ylab =
      ylab,

    save_plot =
      save_plot,

    reference_value =
      reference_value,

    secondary_reference_value =
      secondary_reference_value,

    show_null_line =
      show_null_line,

    show_null_cri_crossings =
      show_null_cri_crossings,

    show_extreme =
      show_extreme,

    show_extreme_inside_only =
      show_extreme_inside_only,

    show_effect_points =
      show_effect_points,

    extreme_direction =
      extreme_direction

  )



  # ==========================================================
  # 4. Cubic
  # ==========================================================

  cat(

    "\n",

    "############################################################\n",

    "# 3. CUBIC POLYNOMIAL MODEL\n",

    "############################################################\n"

  )


  cubic <- bayes_meta_plot(

    data =
      data,

    moderator =
      moderator,

    model =
      "cubic",

    xlab =
      xlab,

    ylab =
      ylab,

    save_plot =
      save_plot,

    reference_value =
      reference_value,

    secondary_reference_value =
      secondary_reference_value,

    show_null_line =
      show_null_line,

    show_null_cri_crossings =
      show_null_cri_crossings,

    show_extreme =
      show_extreme,

    show_extreme_inside_only =
      show_extreme_inside_only,

    show_effect_points =
      show_effect_points,

    extreme_direction =
      extreme_direction

  )



  # ==========================================================
  # 5. 3-knot RCS
  # ==========================================================

  cat(

    "\n",

    "############################################################\n",

    "# 4. 3-KNOT RESTRICTED CUBIC SPLINE\n",

    "############################################################\n"

  )


  rcs <- bayes_meta_plot(

    data =
      data,

    moderator =
      moderator,

    model =
      "rcs",

    xlab =
      xlab,

    ylab =
      ylab,

    save_plot =
      save_plot,

    reference_value =
      reference_value,

    secondary_reference_value =
      secondary_reference_value,

    show_null_line =
      show_null_line,

    show_null_cri_crossings =
      show_null_cri_crossings,

    show_extreme =
      show_extreme,

    show_extreme_inside_only =
      show_extreme_inside_only,

    show_effect_points =
      show_effect_points,

    extreme_direction =
      extreme_direction

  )



  # ==========================================================
  # 6. Complete summaries
  # ==========================================================

  cat(

    "\n\n",

    "============================================================\n",

    " FULL MODEL SUMMARY: LINEAR\n",

    "============================================================\n\n"

  )

  print(
    summary(
      linear$model
    )
  )



  cat(

    "\n\n",

    "============================================================\n",

    " FULL MODEL SUMMARY: QUADRATIC\n",

    "============================================================\n\n"

  )

  print(
    summary(
      quadratic$model
    )
  )



  cat(

    "\n\n",

    "============================================================\n",

    " FULL MODEL SUMMARY: CUBIC\n",

    "============================================================\n\n"

  )

  print(
    summary(
      cubic$model
    )
  )



  cat(

    "\n\n",

    "============================================================\n",

    " FULL MODEL SUMMARY: 3-KNOT RCS\n",

    "============================================================\n\n"

  )

  print(
    summary(
      rcs$model
    )
  )



  # ==========================================================
  # 7. RCS knots
  # ==========================================================

  cat(

    "\n\n",

    "============================================================\n",

    " RCS KNOT LOCATIONS\n",

    "============================================================\n\n"

  )

  print(
    rcs$knots
  )



  # ==========================================================
  # 8. PSIS-LOO
  # ==========================================================

  cat(

    "\n\n",

    "============================================================\n",

    " CALCULATING LOOIC\n",

    "============================================================\n\n"

  )


  loo_linear <- loo(

    linear$model,

    moment_match =
      moment_match

  )


  loo_quadratic <- loo(

    quadratic$model,

    moment_match =
      moment_match

  )


  loo_cubic <- loo(

    cubic$model,

    moment_match =
      moment_match

  )


  loo_rcs <- loo(

    rcs$model,

    moment_match =
      moment_match

  )



  # ==========================================================
  # 9. WAIC
  # ==========================================================

  cat(

    "\n\n",

    "============================================================\n",

    " CALCULATING WAIC\n",

    "============================================================\n\n"

  )


  waic_linear <-
    waic(
      linear$model
    )

  waic_quadratic <-
    waic(
      quadratic$model
    )

  waic_cubic <-
    waic(
      cubic$model
    )

  waic_rcs <-
    waic(
      rcs$model
    )



  # ==========================================================
  # 10. 提取值函数
  # ==========================================================

  get_value <- function(

      object,

      parameter,

      statistic = "Estimate"

  ) {

    as.numeric(

      object$estimates[
        parameter,
        statistic
      ]

    )

  }



  # ==========================================================
  # 11. LOOIC
  # ==========================================================

  looic <- c(

    Linear =
      get_value(
        loo_linear,
        "looic"
      ),

    Quadratic =
      get_value(
        loo_quadratic,
        "looic"
      ),

    Cubic =
      get_value(
        loo_cubic,
        "looic"
      ),

    RCS =
      get_value(
        loo_rcs,
        "looic"
      )

  )



  # ==========================================================
  # 12. LOOIC SE
  # ==========================================================

  looic_se <- c(

    Linear =
      get_value(
        loo_linear,
        "looic",
        "SE"
      ),

    Quadratic =
      get_value(
        loo_quadratic,
        "looic",
        "SE"
      ),

    Cubic =
      get_value(
        loo_cubic,
        "looic",
        "SE"
      ),

    RCS =
      get_value(
        loo_rcs,
        "looic",
        "SE"
      )

  )



  # ==========================================================
  # 13. ELPD LOO
  # ==========================================================

  elpd_loo <- c(

    Linear =
      get_value(
        loo_linear,
        "elpd_loo"
      ),

    Quadratic =
      get_value(
        loo_quadratic,
        "elpd_loo"
      ),

    Cubic =
      get_value(
        loo_cubic,
        "elpd_loo"
      ),

    RCS =
      get_value(
        loo_rcs,
        "elpd_loo"
      )

  )



  # ==========================================================
  # 14. p_LOO
  # ==========================================================

  p_loo <- c(

    Linear =
      get_value(
        loo_linear,
        "p_loo"
      ),

    Quadratic =
      get_value(
        loo_quadratic,
        "p_loo"
      ),

    Cubic =
      get_value(
        loo_cubic,
        "p_loo"
      ),

    RCS =
      get_value(
        loo_rcs,
        "p_loo"
      )

  )



  # ==========================================================
  # 15. WAIC
  # ==========================================================

  waic_value <- c(

    Linear =
      get_value(
        waic_linear,
        "waic"
      ),

    Quadratic =
      get_value(
        waic_quadratic,
        "waic"
      ),

    Cubic =
      get_value(
        waic_cubic,
        "waic"
      ),

    RCS =
      get_value(
        waic_rcs,
        "waic"
      )

  )



  # ==========================================================
  # 16. WAIC SE
  # ==========================================================

  waic_se <- c(

    Linear =
      get_value(
        waic_linear,
        "waic",
        "SE"
      ),

    Quadratic =
      get_value(
        waic_quadratic,
        "waic",
        "SE"
      ),

    Cubic =
      get_value(
        waic_cubic,
        "waic",
        "SE"
      ),

    RCS =
      get_value(
        waic_rcs,
        "waic",
        "SE"
      )

  )



  # ==========================================================
  # 17. ELPD WAIC
  # ==========================================================

  elpd_waic <- c(

    Linear =
      get_value(
        waic_linear,
        "elpd_waic"
      ),

    Quadratic =
      get_value(
        waic_quadratic,
        "elpd_waic"
      ),

    Cubic =
      get_value(
        waic_cubic,
        "elpd_waic"
      ),

    RCS =
      get_value(
        waic_rcs,
        "elpd_waic"
      )

  )



  # ==========================================================
  # 18. p WAIC
  # ==========================================================

  p_waic <- c(

    Linear =
      get_value(
        waic_linear,
        "p_waic"
      ),

    Quadratic =
      get_value(
        waic_quadratic,
        "p_waic"
      ),

    Cubic =
      get_value(
        waic_cubic,
        "p_waic"
      ),

    RCS =
      get_value(
        waic_rcs,
        "p_waic"
      )

  )



  # ==========================================================
  # 19. Delta LOOIC
  # ==========================================================

  delta_looic <-

    looic -
    min(
      looic
    )



  # ==========================================================
  # 20. Delta WAIC
  # ==========================================================

  delta_waic <-

    waic_value -
    min(
      waic_value
    )



  # ==========================================================
  # 21. 最终模型比较表
  # ==========================================================

  criteria <- data.frame(

    Model = c(

      "Linear",

      "Quadratic",

      "Cubic",

      "3-knot RCS"

    ),


    LOOIC =
      round(
        unname(looic),
        3
      ),


    SE_LOOIC =
      round(
        unname(looic_se),
        3
      ),


    Delta_LOOIC =
      round(
        unname(delta_looic),
        3
      ),


    ELPD_LOO =
      round(
        unname(elpd_loo),
        3
      ),


    p_LOO =
      round(
        unname(p_loo),
        3
      ),


    WAIC =
      round(
        unname(waic_value),
        3
      ),


    SE_WAIC =
      round(
        unname(waic_se),
        3
      ),


    Delta_WAIC =
      round(
        unname(delta_waic),
        3
      ),


    ELPD_WAIC =
      round(
        unname(elpd_waic),
        3
      ),


    p_WAIC =
      round(
        unname(p_waic),
        3
      )

  )



  # ==========================================================
  # 22. 按 LOOIC 排序
  # ==========================================================

  criteria <-

    criteria[

      order(
        criteria$LOOIC
      ),

    ]


  rownames(criteria) <- NULL



  # ==========================================================
  # 23. 输出 LOOIC / WAIC
  # ==========================================================

  cat(

    "\n\n",

    "============================================================\n",

    " MODEL COMPARISON: LOOIC / WAIC\n",

    "============================================================\n\n"

  )


  print(

    criteria,

    row.names = FALSE

  )



  # ==========================================================
  # 24. LOO comparison
  # ==========================================================

  loo_compare_result <- loo_compare(

    list(

      Linear =
        loo_linear,

      Quadratic =
        loo_quadratic,

      Cubic =
        loo_cubic,

      `3-knot RCS` =
        loo_rcs

    )

  )


  cat(

    "\n\n",

    "============================================================\n",

    " LOO MODEL COMPARISON\n",

    "============================================================\n\n"

  )


  print(
    loo_compare_result
  )



  # ==========================================================
  # 25. 最优 LOOIC
  # ==========================================================

  best_looic <-

    criteria$Model[
      which.min(
        criteria$LOOIC
      )
    ]



  # ==========================================================
  # 26. 最优 WAIC
  # ==========================================================

  best_waic <-

    criteria$Model[
      which.min(
        criteria$WAIC
      )
    ]



  # ==========================================================
  # 27. 输出最优模型
  # ==========================================================

  cat(

    "\n\n",

    "============================================================\n",

    " BEST MODEL\n",

    "============================================================\n\n"

  )


  cat(

    "Best model based on LOOIC: ",

    best_looic,

    "\n",

    sep = ""

  )


  cat(

    "Best model based on WAIC: ",

    best_waic,

    "\n",

    sep = ""

  )



  # ==========================================================
  # 28. LOO diagnostics
  # ==========================================================

  cat(
    "\n\n===== LOO: LINEAR =====\n\n"
  )

  print(
    loo_linear
  )


  cat(
    "\n\n===== LOO: QUADRATIC =====\n\n"
  )

  print(
    loo_quadratic
  )


  cat(
    "\n\n===== LOO: CUBIC =====\n\n"
  )

  print(
    loo_cubic
  )


  cat(
    "\n\n===== LOO: 3-KNOT RCS =====\n\n"
  )

  print(
    loo_rcs
  )



  # ==========================================================
  # 29. Save CSV
  # ==========================================================

  if (save_results == TRUE) {


    csv_filename <- paste0(

      "Bayesian_",

      moderator,

      "_LOOIC_WAIC_Comparison.csv"

    )


    write.csv(

      criteria,

      csv_filename,

      row.names = FALSE

    )

  }



  # ==========================================================
  # 30. Save full TXT report
  # ==========================================================

  if (save_results == TRUE) {


    txt_filename <- paste0(

      "Bayesian_",

      moderator,

      "_Full_Report.txt"

    )


    report <- capture.output({


      cat(

        "============================================================\n",

        "BAYESIAN META-REGRESSION FULL REPORT\n",

        "Moderator: ",
        moderator,
        "\n",

        "============================================================\n\n",

        sep = ""

      )



      # --------------------------------------------------------
      # Data
      # --------------------------------------------------------

      cat(
        "\n================ DATA =================\n\n"
      )

      cat(
        "Effect sizes used: ",
        linear$n_effects,
        "\n",
        sep = ""
      )

      cat(
        "Studies: ",
        linear$n_studies,
        "\n",
        sep = ""
      )

      cat(
        "Unique moderator values: ",
        linear$n_unique,
        "\n",
        sep = ""
      )



      # --------------------------------------------------------
      # Linear
      # --------------------------------------------------------

      cat(
        "\n\n================ LINEAR =================\n\n"
      )

      print(
        summary(
          linear$model
        )
      )



      # --------------------------------------------------------
      # Quadratic
      # --------------------------------------------------------

      cat(
        "\n\n============== QUADRATIC ================\n\n"
      )

      print(
        summary(
          quadratic$model
        )
      )



      # --------------------------------------------------------
      # Cubic
      # --------------------------------------------------------

      cat(
        "\n\n================ CUBIC ==================\n\n"
      )

      print(
        summary(
          cubic$model
        )
      )



      # --------------------------------------------------------
      # RCS
      # --------------------------------------------------------

      cat(
        "\n\n============== 3-KNOT RCS ===============\n\n"
      )

      print(
        summary(
          rcs$model
        )
      )



      # --------------------------------------------------------
      # Knots
      # --------------------------------------------------------

      cat(
        "\n\n================ RCS KNOTS ===============\n\n"
      )

      print(
        rcs$knots
      )



      # --------------------------------------------------------
      # LOOIC / WAIC
      # --------------------------------------------------------

      cat(
        "\n\n============== LOOIC / WAIC =============\n\n"
      )

      print(
        criteria,
        row.names = FALSE
      )



      # --------------------------------------------------------
      # LOO Compare
      # --------------------------------------------------------

      cat(
        "\n\n============== LOO COMPARE ==============\n\n"
      )

      print(
        loo_compare_result
      )



      # --------------------------------------------------------
      # Best
      # --------------------------------------------------------

      cat(
        "\n\n================ BEST ====================\n\n"
      )

      cat(

        "Best model based on LOOIC: ",

        best_looic,

        "\n",

        sep = ""

      )


      cat(

        "Best model based on WAIC: ",

        best_waic,

        "\n",

        sep = ""

      )



      # --------------------------------------------------------
      # LOO diagnostics
      # --------------------------------------------------------

      cat(
        "\n\n========== LOO LINEAR ==========\n\n"
      )

      print(
        loo_linear
      )


      cat(
        "\n\n========== LOO QUADRATIC =======\n\n"
      )

      print(
        loo_quadratic
      )


      cat(
        "\n\n========== LOO CUBIC ===========\n\n"
      )

      print(
        loo_cubic
      )


      cat(
        "\n\n========== LOO 3-KNOT RCS ======\n\n"
      )

      print(
        loo_rcs
      )

    })


    writeLines(

      report,

      con =
        txt_filename

    )

  }



  # ==========================================================
  # 31. Return everything
  # ==========================================================

  invisible(

    list(


      # Four models
      linear =
        linear,

      quadratic =
        quadratic,

      cubic =
        cubic,

      rcs =
        rcs,


      # LOO
      loo = list(

        linear =
          loo_linear,

        quadratic =
          loo_quadratic,

        cubic =
          loo_cubic,

        rcs =
          loo_rcs

      ),


      # WAIC
      waic = list(

        linear =
          waic_linear,

        quadratic =
          waic_quadratic,

        cubic =
          waic_cubic,

        rcs =
          waic_rcs

      ),


      # Comparison table
      criteria =
        criteria,


      # LOO compare
      loo_compare =
        loo_compare_result,


      # Best
      best_LOOIC =
        best_looic,

      best_WAIC =
        best_waic

    )

  )

}


# ============================================================
# PART 3：只重绘已有图，不重新拟合 Bayesian 模型
#
# 用法（先在 R 中显示需要修复的那张 ggplot）：
#   source(file.choose(), encoding = "UTF-8")  # 选择本 V4 文件
#   p_fixed <- redraw_key_labels()
#
# 也可显式指定某个已拟合结果：
#   p_fixed <- redraw_key_labels(你的结果对象$quadratic$plot)
#   p_fixed <- redraw_key_labels(你的结果对象$quadratic)
#
# 默认在 getwd() 下保存一张带 V4 和时间戳的新 PNG，不覆盖旧图。
# 仅替换关键点文字图层；数值、锚点、曲线、虚线及 CrI 数据不变。
# ============================================================
redraw_key_labels <- function(
    plot = NULL,
    filename = NULL,
    save_plot = TRUE,
    width = 8,
    height = 6,
    dpi = 600
) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("请先安装 ggplot2。", call. = FALSE)
  }

  if (is.null(plot)) {
    plot <- ggplot2::last_plot()
  }

  # 兼容 bayes_meta_plot() 返回的单模型结果列表。
  if (!inherits(plot, "ggplot") && is.list(plot) &&
      inherits(plot$plot, "ggplot")) {
    plot <- plot$plot
  }

  if (!inherits(plot, "ggplot")) {
    stop(
      paste0(
        "没有可重绘的 ggplot 对象。请先显示目标图，或把已拟合结果的 $plot 传入。",
        "本函数不读取 PNG 截图，也不会重新拟合模型。"
      ),
      call. = FALSE
    )
  }

  if (!is.logical(save_plot) || length(save_plot) != 1L || is.na(save_plot)) {
    stop("save_plot 必须为 TRUE 或 FALSE。", call. = FALSE)
  }
  dimensions <- list(width = width, height = height, dpi = dpi)
  valid_dimensions <- vapply(
    dimensions,
    function(z) is.numeric(z) && length(z) == 1L && is.finite(z) && z > 0,
    logical(1)
  )
  if (!all(valid_dimensions)) {
    stop("width、height 和 dpi 必须为正的有限数值。", call. = FALSE)
  }

  fixed_plot <- plot
  n_crossing_layers <- 0L
  n_extreme_layers <- 0L

  for (i in seq_along(plot$layers)) {
    layer <- plot$layers[[i]]
    if (!inherits(layer$geom, "GeomText")) next

    d <- layer$data
    if (!is.data.frame(d) || nrow(d) == 0L ||
        !all(c("x", "Label_y", "Label", "Type") %in% names(d))) next

    point_types <- as.character(d$Type)
    is_extreme <- all(point_types %in% c("Local maximum", "Local minimum"))
    is_crossing <- all(grepl("^95% CrI x ", point_types))

    if (!is_extreme && !is_crossing) next

    # 直接换成和新母函数相同的文字图层；不修改原 layer 的环境。
    # 复用原数据中的 Label 和 Label_y，所以数值与锚点均保留。
    fixed_plot$layers[[i]] <- bayes_key_label_layer(
      data = d,
      colour = if (is_extreme) "#8B1A1A" else "black"
    )

    if (is_extreme) {
      n_extreme_layers <- n_extreme_layers + 1L
    } else {
      n_crossing_layers <- n_crossing_layers + 1L
    }
  }

  if (n_crossing_layers + n_extreme_layers == 0L) {
    stop(
      paste0(
        "当前图中未找到这份母函数生成的交点/峰谷文字图层。",
        "请先 print(目标结果$plot)，再运行 redraw_key_labels()；",
        "也可以直接传入目标结果$plot。"
      ),
      call. = FALSE
    )
  }

  print(fixed_plot)

  if (save_plot) {
    if (is.null(filename)) {
      stem <- paste0(
        "Bayesian_交点峰谷同字体_V4_",
        format(Sys.time(), "%Y%m%d_%H%M%S")
      )
      filename <- paste0(stem, ".png")
      suffix <- 1L
      while (file.exists(filename)) {
        filename <- paste0(stem, "_", suffix, ".png")
        suffix <- suffix + 1L
      }
    }
    if (!is.character(filename) || length(filename) != 1L ||
        is.na(filename) || !nzchar(filename)) {
      stop("filename 必须是一个非空文件名。", call. = FALSE)
    }
    output_dir <- dirname(filename)
    if (!dir.exists(output_dir)) {
      dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    }
    if (!dir.exists(output_dir)) {
      stop("无法创建输出文件夹：", output_dir, call. = FALSE)
    }

    ggplot2::ggsave(
      filename = filename,
      plot = fixed_plot,
      width = width,
      height = height,
      units = "in",
      dpi = dpi,
      bg = "white"
    )
    message("新版图片已保存：", normalizePath(filename, winslash = "/"))
  }

  message(
    "V4 重绘完成：交点文字图层 ", n_crossing_layers,
    " 个；峰谷文字图层 ", n_extreme_layers,
    " 个。统一 size=", bayes_key_label_style()$size,
    "、bold、sans、lineheight=", bayes_key_label_style()$lineheight,
    "；只区分黑色和深红色。未重新拟合模型。"
  )
  invisible(fixed_plot)
}

attr(bayes_meta_plot, "label_style_version") <- "V4_SAME_FONT"
message("已加载 V4：交点与峰谷统一字号 4.8、加粗，仅颜色不同。")
