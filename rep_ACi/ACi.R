# A-Ci curves - tomato and hemp
# Farquhar-von Caemmerer-Berry fits

input <- "data/ACi.xlsx"
out <- "results"
patm <- 101  # kPa

packages <- c("readxl", "dplyr", "tidyr", "ggplot2", "patchwork", "plantecophys",
              "agricolae", "lmerTest", "emmeans", "multcomp", "multcompView",
              "writexl", "officer", "flextable")
missing <- setdiff(packages, rownames(installed.packages()))
if (length(missing)) stop("Install R packages: ", paste(missing, collapse = ", "))
invisible(lapply(packages, library, character.only = TRUE))

if (!file.exists(input)) stop("Input not found: ", input)
dir.create(out, showWarnings = FALSE)
options(contrasts = c("contr.sum", "contr.poly"))

stages <- list(Tomato = c("100_90", "60_50", "20_10"),
               Hemp   = c("100_90", "40_30", "10_0"))
trts <- c("WS_NOI", "WS_MIX")
blue <- "#0A6488"
yellow <- "#F8B41A"
cols <- c(WS_NOI = blue, WS_MIX = yellow)

sig <- function(p) {
  if (length(p) == 0 || !is.finite(p)) return("NA")
  if (p < .001) "***" else if (p < .01) "**" else if (p < .05) "*" else "ns"
}
fmt <- function(x, n = 1) ifelse(is.finite(x), sprintf(paste0("%.", n, "f"), x), "NA")

# Data and plant identifiers
raw <- as.data.frame(readxl::read_excel(input))
needed <- c("Experiment", "FTSW_class", "Replicate", "Treatment", "Ci", "A", "Tleaf", "PARi")
if (!all(needed %in% names(raw))) stop("Missing columns: ", paste(setdiff(needed, names(raw)), collapse = ", "))
raw <- raw[, needed]
for (v in c("Ci", "A", "Tleaf", "PARi")) raw[[v]] <- as.numeric(raw[[v]])
if (anyNA(raw) || any(!is.finite(as.matrix(raw[, c("Ci", "A", "Tleaf", "PARi")]))))
  stop("Missing or non-finite values in the input")
if (any(raw$Ci <= 0 | raw$PARi <= 0)) stop("Non-positive Ci or PARi")
for (v in c("Experiment", "FTSW_class", "Treatment", "Replicate")) raw[[v]] <- as.character(raw[[v]])
if (!setequal(unique(raw$Experiment), names(stages)) ||
    !setequal(unique(raw$Treatment), trts)) stop("Unexpected species or treatment")
for (sp in names(stages))
  if (!setequal(unique(raw$FTSW_class[raw$Experiment == sp]), stages[[sp]]))
    stop("Unexpected stages in ", sp)

raw$PlantID <- paste(raw$Experiment, raw$Treatment, raw$Replicate, sep = "_")
raw$CurveID <- paste(raw$PlantID, raw$FTSW_class, sep = "_")
design <- raw |>
  dplyr::distinct(Experiment, Treatment, FTSW_class, PlantID) |>
  dplyr::count(Experiment, Treatment, FTSW_class, name = "n")
if (any(design$n != 3) || nrow(design) != 12 || length(unique(raw$CurveID)) != 36)
  stop("Expected 36 curves: three plants per treatment and stage")
if (any(table(unique(raw[, c("PlantID", "FTSW_class")])$PlantID) != 3))
  stop("Plant identifiers are not repeated across three FTSW stages")

# Individual FvCB fits
fit_one <- function(d, method) {
  tryCatch(plantecophys::fitaci(
    data = data.frame(Photo = d$A, Ci = d$Ci, Tleaf = d$Tleaf, PARi = d$PARi),
    varnames = list(ALEAF = "Photo", Tleaf = "Tleaf", Ci = "Ci", PPFD = "PARi"),
    Patm = patm, Tcorrect = TRUE, fitmethod = method, algorithm = "default",
    citransition = NULL, fitTPU = FALSE, useRd = FALSE, gmeso = NULL
  ), error = function(e) e)
}

fit_error <- function(f) {
  if (inherits(f, "error")) return(conditionMessage(f))
  p <- f$pars
  if (!is.matrix(p) || !all(c("Vcmax", "Jmax") %in% rownames(p)) ||
      !("Estimate" %in% colnames(p))) return("Missing model coefficients")
  v <- as.numeric(p[c("Vcmax", "Jmax"), "Estimate"])
  if (any(!is.finite(v)) || any(v <= 0)) return("Invalid Vcmax/Jmax")
  if (identical(as.character(f$fitmethod), "bilinear") && v[2] >= 999999)
    return("Jmax unconstrained in bilinear fit")
  if (is.null(f$df) || !all(c("Ameas", "Amodel") %in% names(f$df)) ||
      any(!is.finite(f$df$Ameas)) || any(!is.finite(f$df$Amodel)))
    return("Missing or invalid model predictions")
  NULL
}

curves <- split(raw, raw$CurveID)
fits <- list()
rows <- vector("list", length(curves))
for (i in seq_along(curves)) {
  d <- curves[[i]][order(curves[[i]]$Ci), ]
  id <- d$CurveID[1]
  r <- d[1, c("Experiment", "Treatment", "FTSW_class", "Replicate", "PlantID", "CurveID")]
  r$n_points <- nrow(d)
  r$Ci_min <- min(d$Ci)
  r$Ci_max <- max(d$Ci)
  r$Amax <- max(d$A)  # Observed maximum, not a fitted coefficient
  r$fit_method <- r$status <- r$error <- NA_character_
  for (v in c("Vcmax", "Jmax", "Rd", "R2", "RMSE", "Vcmax_low", "Vcmax_high", "Jmax_low", "Jmax_high"))
    r[[v]] <- NA_real_

  f <- fit_one(d, "default")
  problem <- fit_error(f)
  default_error <- if (is.null(problem)) "" else problem
  if (!is.null(problem)) {
    f <- fit_one(d, "bilinear")
    problem <- fit_error(f)
  }
  r$default_error <- default_error
  if (!is.null(problem)) {
    r$status <- "failed"
    r$error <- problem
    rows[[i]] <- r
    next
  }

  r$status <- "ok"
  r$fit_method <- as.character(f$fitmethod)
  estimate <- function(name) as.numeric(f$pars[name, "Estimate"])
  r$Vcmax <- estimate("Vcmax")
  r$Jmax <- estimate("Jmax")
  if ("Rd" %in% rownames(f$pars)) r$Rd <- estimate("Rd")
  pred <- f$df
  rss <- sum((pred$Ameas - pred$Amodel)^2)
  tss <- sum((pred$Ameas - mean(pred$Ameas))^2)
  r$R2 <- if (tss > 0) 1 - rss / tss else NA_real_
  r$RMSE <- sqrt(rss / nrow(pred))

  # Fit-level intervals are available only for the nonlinear fit.
  if (r$fit_method == "default" && !is.null(f$nlsfit)) {
    se <- tryCatch(summary(f$nlsfit)$parameters, error = function(e) NULL)
    df <- tryCatch(df.residual(f$nlsfit), error = function(e) NA_real_)
    if (!is.null(se) && is.finite(df) && df > 0) {
      for (v in c("Vcmax", "Jmax")) if (v %in% rownames(se)) {
        margin <- qt(.975, df) * se[v, "Std. Error"]
        r[[paste0(v, "_low")]] <- r[[v]] - margin
        r[[paste0(v, "_high")]] <- r[[v]] + margin
      }
    }
  }
  fits[[id]] <- f
  rows[[i]] <- r
}
individual <- dplyr::bind_rows(rows)
write.csv(individual, file.path(out, "individual_fits.csv"), row.names = FALSE, na = "")
if (!length(fits)) stop("No valid fits; inspect individual_fits.csv")

# Group summaries and statistics
long <- individual |>
  tidyr::pivot_longer(c(Amax, Vcmax, Jmax), names_to = "Parameter", values_to = "Value") |>
  dplyr::filter(is.finite(Value) & (Parameter == "Amax" | status == "ok"))
means <- long |>
  dplyr::group_by(Experiment, FTSW_class, Treatment, Parameter) |>
  dplyr::summarise(n = dplyr::n(), Mean = mean(Value), SE = if (n() > 1) sd(Value) / sqrt(n()) else NA_real_, .groups = "drop") |>
  dplyr::mutate(CI_low = ifelse(n > 1, Mean - qt(.975, n - 1) * SE, NA_real_),
                CI_high = ifelse(n > 1, Mean + qt(.975, n - 1) * SE, NA_real_))
quality <- individual |>
  dplyr::filter(status == "ok") |>
  dplyr::group_by(Experiment, FTSW_class, Treatment) |>
  dplyr::summarise(R2 = mean(R2, na.rm = TRUE), R2_SE = if (n() > 1) sd(R2) / sqrt(n()) else NA_real_,
                   n_default = sum(fit_method == "default"), n_bilinear = sum(fit_method == "bilinear"), .groups = "drop")

oneway <- list()
hsd_letters <- list()
for (sp in names(stages)) for (st in stages[[sp]]) for (v in c("Amax", "Jmax", "Vcmax")) {
  d <- dplyr::filter(long, Experiment == sp, FTSW_class == st, Parameter == v)
  d$Treatment <- factor(d$Treatment, levels = trts)
  a <- if (length(unique(d$Treatment)) == 2 && nrow(d) >= 4)
    tryCatch(aov(Value ~ Treatment, data = d), error = function(e) NULL) else NULL
  pv <- if (is.null(a)) NA_real_ else summary(a)[[1]][["Pr(>F)"]][1]
  oneway[[length(oneway) + 1]] <- data.frame(Experiment = sp, FTSW_class = st, Parameter = v,
                                           p = pv, sig = sig(pv))
  h <- if (is.null(a)) NULL else tryCatch(agricolae::HSD.test(a, "Treatment", group = TRUE), error = function(e) NULL)
  if (!is.null(h) && !is.null(h$groups))
    hsd_letters[[length(hsd_letters) + 1]] <- data.frame(Experiment = sp, FTSW_class = st,
      Parameter = v, Treatment = rownames(h$groups), lower = trimws(h$groups$groups))
}
oneway <- dplyr::bind_rows(oneway)
hsd_letters <- dplyr::bind_rows(hsd_letters)
if (!nrow(hsd_letters)) hsd_letters <- data.frame(
  Experiment = character(), FTSW_class = character(), Parameter = character(),
  Treatment = character(), lower = character())

lmm_tests <- list()
lmm_pairs <- list()
lmm_letters <- list()
for (sp in names(stages)) for (v in c("Amax", "Jmax", "Vcmax")) {
  d <- dplyr::filter(long, Experiment == sp, Parameter == v)
  d$FTSW_class <- factor(d$FTSW_class, levels = stages[[sp]])
  d$Treatment <- factor(d$Treatment, levels = trts)
  d$PlantID <- factor(d$PlantID)
  m <- tryCatch(lmerTest::lmer(Value ~ Treatment * FTSW_class + (1 | PlantID), data = d),
                error = function(e) NULL)
  if (is.null(m)) next
  a <- tryCatch(as.data.frame(anova(m, type = 3, ddf = "Satterthwaite")), error = function(e) NULL)
  if (!is.null(a)) {
    a$Effect <- rownames(a)
    a$Experiment <- sp
    a$Parameter <- v
    a$singular <- lme4::isSingular(m)
    lmm_tests[[length(lmm_tests) + 1]] <- a
  }
  em <- tryCatch(emmeans::emmeans(m, ~ Treatment * FTSW_class), error = function(e) NULL)
  if (is.null(em)) next
  p <- tryCatch(as.data.frame(pairs(em, adjust = "tukey")), error = function(e) NULL)
  if (!is.null(p)) {
    p$Experiment <- sp
    p$Parameter <- v
    lmm_pairs[[length(lmm_pairs) + 1]] <- p
  }
  cl <- tryCatch(as.data.frame(multcomp::cld(em, Letters = LETTERS, adjust = "tukey", sort = FALSE)),
                 error = function(e) NULL)
  if (!is.null(cl))
    lmm_letters[[length(lmm_letters) + 1]] <- data.frame(Experiment = sp, Parameter = v,
      Treatment = as.character(cl$Treatment), FTSW_class = as.character(cl$FTSW_class),
      upper = trimws(cl$.group))
}
lmm_tests <- dplyr::bind_rows(lmm_tests)
lmm_pairs <- dplyr::bind_rows(lmm_pairs)
lmm_letters <- dplyr::bind_rows(lmm_letters)
if (!nrow(lmm_tests)) lmm_tests <- data.frame(Note = "LMM did not return results")
if (!nrow(lmm_pairs)) lmm_pairs <- data.frame(Note = "Post-hoc comparisons unavailable")
if (!nrow(lmm_letters)) lmm_letters <- data.frame(
  Experiment = character(), Parameter = character(), Treatment = character(),
  FTSW_class = character(), upper = character())

summary_table <- means |>
  dplyr::left_join(quality, by = c("Experiment", "FTSW_class", "Treatment")) |>
  dplyr::left_join(oneway, by = c("Experiment", "FTSW_class", "Parameter")) |>
  dplyr::left_join(hsd_letters, by = c("Experiment", "FTSW_class", "Treatment", "Parameter")) |>
  dplyr::left_join(lmm_letters, by = c("Experiment", "FTSW_class", "Treatment", "Parameter")) |>
  dplyr::mutate(label = paste0(fmt(Mean), " ± ", fmt(SE),
                               ifelse(is.na(lower) | sig == "ns", "", lower),
                               ifelse(is.na(upper), "", upper)),
                CI95 = paste0("[", fmt(CI_low), ", ", fmt(CI_high), "]"),
                fit_R2 = paste0(fmt(R2, 3), " ± ", fmt(R2_SE, 3)))
wide <- summary_table |>
  dplyr::select(Experiment, FTSW_class, Treatment, Parameter, label, CI95, n, sig, fit_R2) |>
  tidyr::pivot_wider(names_from = Parameter, values_from = c(label, CI95, n, sig), names_glue = "{Parameter}_{.value}") |>
  dplyr::arrange(Experiment, FTSW_class, Treatment)

# Figure 2
raw$Ci_bin <- ifelse(raw$Ci < 450, round(raw$Ci / 40) * 40,
                     ifelse(raw$Ci < 900, round(raw$Ci / 85) * 85, round(raw$Ci / 160) * 160))
points <- raw |>
  dplyr::group_by(Experiment, Treatment, FTSW_class, PlantID, Ci_bin) |>
  dplyr::summarise(Ci = mean(Ci), A = mean(A), .groups = "drop") |>
  dplyr::group_by(Experiment, Treatment, FTSW_class, Ci_bin) |>
  dplyr::summarise(n = n(), Ci = mean(Ci), A = mean(A),
    Ci_SE = if (n() > 1) sd(Ci) / sqrt(n()) else NA_real_,
    A_SE = if (n() > 1) sd(A) / sqrt(n()) else NA_real_, .groups = "drop") |>
  dplyr::filter(n >= 2)

line_rows <- list()
for (sp in names(stages)) for (st in stages[[sp]]) for (tr in trts) {
  selected <- dplyr::filter(individual, Experiment == sp, FTSW_class == st, Treatment == tr, status == "ok")
  if (!nrow(selected)) next
  lo <- max(selected$Ci_min)
  hi <- min(selected$Ci_max)
  if (lo >= hi) next
  x <- seq(lo, hi, length.out = 240)
  y <- lapply(selected$CurveID, function(id)
    tryCatch(as.numeric(fits[[id]]$Photosyn(Ci = x * patm / 100)$ALEAF),
             error = function(e) rep(NA_real_, length(x))))
  line_rows[[length(line_rows) + 1]] <- data.frame(Experiment = sp, FTSW_class = st,
    Treatment = tr, Ci = x, A = rowMeans(do.call(cbind, y), na.rm = TRUE))
}
lines <- dplyr::bind_rows(line_rows)

panel_theme <- function() ggplot2::theme_classic(base_size = 10) +
  ggplot2::theme(panel.border = ggplot2::element_rect(colour = "#444444", fill = NA, linewidth = .45),
                 plot.margin = ggplot2::margin(7, 6, 6, 6), legend.position = "none",
                 plot.tag = ggplot2::element_text(size = 11, face = "bold"),
                 plot.tag.position = c(.01, 1.02))

aci_panel <- function(sp, st, tag) {
  p <- dplyr::filter(points, Experiment == sp, FTSW_class == st)
  l <- dplyr::filter(lines, Experiment == sp, FTSW_class == st)
  q <- dplyr::filter(quality, Experiment == sp, FTSW_class == st)
  r2 <- function(tr) { v <- q$R2[q$Treatment == tr]; if (length(v)) fmt(v, 4) else "NA" }
  lab <- paste0("WS_NOI R² = ", r2("WS_NOI"), "\nWS_MIX R² = ", r2("WS_MIX"))
  fill <- if (sp == "Tomato") cols else c(WS_NOI = "white", WS_MIX = "white")
  xmax <- max(1950, max(p$Ci, na.rm = TRUE) * 1.03, max(l$Ci, na.rm = TRUE) * 1.02)
  ymax <- max(65, max(p$A + p$A_SE, na.rm = TRUE) * 1.18, max(l$A, na.rm = TRUE) * 1.13)
  ggplot2::ggplot() +
    ggplot2::geom_segment(data = p, ggplot2::aes(x = Ci, xend = Ci, y = A - A_SE, yend = A + A_SE, colour = Treatment), linewidth = .4, na.rm = TRUE) +
    ggplot2::geom_segment(data = p, ggplot2::aes(x = Ci - Ci_SE, xend = Ci + Ci_SE, y = A, yend = A, colour = Treatment), linewidth = .4, na.rm = TRUE) +
    ggplot2::geom_line(data = l, ggplot2::aes(x = Ci, y = A, colour = Treatment), linewidth = .85) +
    ggplot2::geom_point(data = p, ggplot2::aes(x = Ci, y = A, shape = Treatment, fill = Treatment, colour = Treatment), size = 2, stroke = .8) +
    ggplot2::scale_colour_manual(values = cols) + ggplot2::scale_fill_manual(values = fill) +
    ggplot2::scale_shape_manual(values = c(WS_NOI = 22, WS_MIX = 21)) +
    ggplot2::annotate("text", x = xmax * .025, y = ymax * .975, label = lab,
                      hjust = 0, vjust = 1, size = 2.7, fontface = "bold") +
    ggplot2::coord_cartesian(xlim = c(0, xmax), ylim = c(min(-2, min(p$A - p$A_SE, na.rm = TRUE)), ymax), clip = "off") +
    ggplot2::labs(x = expression(C[i]~(mu*mol~mol^{-1})), y = expression(A~(mu*mol~CO[2]~m^{-2}~s^{-1})), tag = paste0(tag, ")")) +
    panel_theme()
}

hatch <- function(left, right, height, step = 12, rise = 18) {
  if (!is.finite(height) || height <= 0) return(data.frame())
  dplyr::bind_rows(lapply(seq(-rise, height + rise, by = step), function(z) {
    a <- max(0, -z / rise)
    b <- min(1, (height - z) / rise)
    if (a >= b) return(NULL)
    data.frame(x = left + (right - left) * a, y = z + a * rise,
               xend = left + (right - left) * b, yend = z + b * rise)
  }))
}

bar_panel <- function(sp, st, tag) {
  d <- dplyr::filter(summary_table, Experiment == sp, FTSW_class == st)
  d$Parameter <- factor(d$Parameter, levels = c("Amax", "Jmax", "Vcmax"))
  d$center <- as.numeric(d$Parameter) + ifelse(d$Treatment == "WS_NOI", -.21, .21)
  d$left <- d$center - .20
  d$right <- d$center + .20
  top <- max(330, max(d$Mean + d$SE, na.rm = TRUE) * 1.3)
  marks <- dplyr::bind_rows(lapply(seq_len(nrow(d)), function(i)
    hatch(d$left[i], d$right[i], d$Mean[i])))
  brackets <- dplyr::bind_rows(lapply(seq_along(levels(d$Parameter)), function(i) {
    x <- d[d$Parameter == levels(d$Parameter)[i], ]
    if (nrow(x) != 2) return(NULL)
    data.frame(xmin = i - .39, xmax = i + .39,
               y = max(x$Mean + ifelse(is.finite(x$SE), x$SE, 0)) + 12,
               label = x$sig[1])
  }))
  g <- ggplot2::ggplot() +
    ggplot2::geom_rect(data = d, ggplot2::aes(xmin = left, xmax = right, ymin = 0, ymax = Mean, fill = Treatment), colour = "#303030", linewidth = .45) +
    ggplot2::scale_fill_manual(values = cols)
  if (sp == "Hemp" && nrow(marks))
    g <- g + ggplot2::geom_segment(data = marks, ggplot2::aes(x = x, y = y, xend = xend, yend = yend), colour = "#5E666A", alpha = .75, linewidth = .24)
  g +
    ggplot2::geom_errorbar(data = d, ggplot2::aes(x = center, ymin = Mean - SE, ymax = Mean + SE), width = .1, linewidth = .48, na.rm = TRUE) +
    ggplot2::geom_text(data = d[!is.na(d$lower) & d$sig != "ns", ],
                       ggplot2::aes(x = center, y = Mean + SE + 5, label = lower), size = 3, fontface = "bold", na.rm = TRUE) +
    ggplot2::geom_segment(data = brackets, ggplot2::aes(x = xmin, xend = xmax, y = y, yend = y), linewidth = .48) +
    ggplot2::geom_segment(data = brackets, ggplot2::aes(x = xmin, xend = xmin, y = y - 4, yend = y), linewidth = .48) +
    ggplot2::geom_segment(data = brackets, ggplot2::aes(x = xmax, xend = xmax, y = y - 4, yend = y), linewidth = .48) +
    ggplot2::geom_text(data = brackets, ggplot2::aes(x = (xmin + xmax) / 2, y = y + 4, label = label), vjust = 0, size = 3.2) +
    ggplot2::scale_x_continuous(breaks = 1:3, labels = expression(A[max], J[max], V[cmax]), limits = c(.52, 3.48), expand = c(0, 0)) +
    ggplot2::coord_cartesian(ylim = c(0, top), clip = "off") +
    ggplot2::labs(x = "Photosynthetic parameters", y = expression(mu*mol~m^{-2}~s^{-1}), tag = paste0(tag, ")")) +
    panel_theme()
}

stage_title <- function(st) {
  label <- switch(st, "100_90" = expression(FTSW[100-90]), "60_50" = expression(FTSW[60-50]),
                  "20_10" = expression(FTSW[20-10]), "40_30" = expression(FTSW[40-30]),
                  "10_0" = expression(FTSW[10-0]))
  patchwork::wrap_elements(full = grid::textGrob(label, gp = grid::gpar(fontsize = 10.5)))
}

legend_panel <- function(sp) {
  d <- data.frame(x = c(1.1, 2.1), y = 1, Treatment = trts)
  ggplot2::ggplot(d, ggplot2::aes(x, y)) +
    ggplot2::annotate("text", x = .5, y = 1, label = "treatments", size = 3.5) +
    ggplot2::geom_point(ggplot2::aes(fill = Treatment, colour = Treatment, shape = Treatment), size = 3, stroke = .9) +
    ggplot2::geom_text(ggplot2::aes(label = Treatment), nudge_x = .22, hjust = 0, size = 3.3) +
    ggplot2::scale_fill_manual(values = if (sp == "Tomato") cols else c(WS_NOI = "white", WS_MIX = "white")) +
    ggplot2::scale_colour_manual(values = cols) +
    ggplot2::scale_shape_manual(values = c(WS_NOI = 22, WS_MIX = 21)) +
    ggplot2::coord_cartesian(xlim = c(0, 3.1), ylim = c(.7, 1.3)) +
    ggplot2::theme_void() + ggplot2::theme(legend.position = "none")
}

experiment_panel <- function(sp) {
  tags <- if (sp == "Tomato") letters[1:6] else letters[7:12]
  pairs <- lapply(seq_along(stages[[sp]]), function(i) {
    st <- stages[[sp]][i]
    row <- aci_panel(sp, st, tags[2 * i - 1]) | bar_panel(sp, st, tags[2 * i])
    patchwork::wrap_plots(stage_title(st), row, ncol = 1, heights = c(.10, 1))
  })
  header <- patchwork::wrap_elements(full = grid::textGrob(paste(sp, "Experiment"), gp = grid::gpar(fontsize = 19)))
  patchwork::wrap_plots(header, patchwork::wrap_plots(pairs, ncol = 1), legend_panel(sp),
                        ncol = 1, heights = c(.12, 2.95, .13))
}
fig <- experiment_panel("Tomato") | experiment_panel("Hemp")
for (ext in c("pdf", "png", "tiff")) {
  if (ext == "tiff") {
    ggplot2::ggsave(file.path(out, "Figure_2.tiff"), fig,
                    width = 17, height = 12, units = "in", dpi = 300, compression = "lzw")
  } else {
    ggplot2::ggsave(file.path(out, paste0("Figure_2.", ext)), fig,
                    width = 17, height = 12, units = "in", dpi = 300)
  }
}

# Tables and reproducibility
writexl::write_xlsx(list(
  "Tables_S4_S5" = wide, "Group_means" = summary_table, "Individual_fits" = individual,
  "One_way_ANOVA" = oneway, "Tukey_HSD" = hsd_letters,
  "LMM" = lmm_tests, "LMM_pairwise" = lmm_pairs, "LMM_letters" = lmm_letters,
  "Fit_quality" = quality), file.path(out, "ACi_results.xlsx"))

# Export for supplementary material.
doc <- officer::read_docx()
doc <- officer::body_set_default_section(doc, officer::prop_section(
  page_size = officer::page_size(orient = "landscape"),
  page_margins = officer::page_mar(top = .6, bottom = .6, left = .6, right = .6)))
for (sp in names(stages)) {
  sn <- if (sp == "Tomato") "S4" else "S5"
  doc <- officer::body_add_par(doc, paste("Table", sn, "-", sp), style = "heading 1")
  for (st in stages[[sp]]) {
    d <- dplyr::filter(wide, Experiment == sp, FTSW_class == st)
    display <- data.frame(
      Treatment = d$Treatment,
      Amax = d$Amax_label,
      Jmax = d$Jmax_label,
      `Jmax 95% CI` = d$Jmax_CI95,
      Vcmax = d$Vcmax_label,
      `Vcmax 95% CI` = d$Vcmax_CI95,
      `R² (mean ± SE)` = d$fit_R2,
      check.names = FALSE)
    p <- dplyr::filter(oneway, Experiment == sp, FTSW_class == st)
    code <- function(v) { s <- p$sig[p$Parameter == v]; if (length(s)) s else "NA" }
    display <- rbind(display, data.frame(
      Treatment = "1-way ANOVA", Amax = code("Amax"), Jmax = code("Jmax"),
      `Jmax 95% CI` = "", Vcmax = code("Vcmax"), `Vcmax 95% CI` = "",
      `R² (mean ± SE)` = "", check.names = FALSE))
    doc <- officer::body_add_par(doc, paste("FTSW", gsub("_", "-", st)), style = "heading 2")
    tab <- flextable::flextable(display) |>
      flextable::font(fontname = "Times New Roman", part = "all") |>
      flextable::fontsize(size = 9, part = "all") |>
      flextable::bold(part = "header") |>
      flextable::theme_booktabs() |>
      flextable::align(align = "center", part = "all") |>
      flextable::autofit()
    doc <- flextable::body_add_flextable(doc, tab)
  }
  doc <- officer::body_add_par(doc,
    "Values are mean ± SE. Confidence intervals refer to biological group means. Lowercase letters: Tukey HSD within a stage; uppercase letters: Tukey-adjusted LMM comparisons across stages.",
    style = "Normal")
}
print(doc, target = file.path(out, "Tables_S4_S5.docx"))

