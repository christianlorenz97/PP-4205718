# OJIP fluorescence: tomato and hemp experiments

# install.packages(c("readxl", "openxlsx", "multcompView"))

library(readxl)
library(openxlsx)
library(multcompView)

species <- c("tomato", "hemp")
groups <- c("WS_NOI", "WS_MIX", "WW_NOI", "WW_MIX")
ws <- groups[1:2]
parameters <- c("Fo", "Fm", "Fv_Fm", "Fv_Fo", "ABS_RC", "DIo_RC",
                "TRo_RC", "ETo_RC", "REo_RC", "psi_Eo", "phi_Eo", "PI_abs")
labels <- c("F0", "FM", "FV/FM", "FV/F0", "ABS/RC", "DI0/RC",
            "TR0/RC", "ET0/RC", "RE0/RC", "\u03a8E0", "\u03a6E0", "PIABS")
col <- c(WS_NOI = "deepskyblue4", WS_MIX = "goldenrod1")
tests <- c("WS one-way", "WW one-way", "Inoculation", "Water regime", "Interaction")

if (!file.exists("data/tomato_ojip.xlsx")) stop("Run from the repository folder.")
dir.create("results", showWarnings = FALSE)

se <- function(x) sd(x) / sqrt(length(x))
stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))
mean_se <- function(m, s) {
  digits <- if (s > 0) min(6, max(0, 1 - floor(log10(s)))) else 4
  paste(formatC(m, digits = digits, format = "f"), "\u00b1",
        formatC(s, digits = digits, format = "f"))
}

# Read the indices and match each curve to its plant ID.
read_data <- function(sp) {
  file <- file.path("data", paste0(sp, "_ojip.xlsx"))
  d <- as.data.frame(read_excel(file, sheet = paste0(sp, "_ojip_indexes")))
  d$group <- factor(paste(d$regime, d$treatments, sep = "_"), levels = groups)
  d$regime <- factor(d$regime, levels = c("WW", "WS"))
  d$treatments <- factor(d$treatments, levels = c("NOI", "MIX"))
  stopifnot(nrow(d) == 12, all(table(d$group) == 3), !anyDuplicated(d$id_plant),
            all(is.finite(as.matrix(d[parameters]))))

  raw <- as.data.frame(read_excel(file, sheet = paste0(sp, "_ojip_curves"),
                                  col_names = FALSE, col_types = "text",
                                  .name_repair = "minimal"))
  keys <- paste(unlist(raw[1, -1]), unlist(raw[2, -1]), unlist(raw[3, -1]), sep = "_")
  ids <- paste(d$group, d$id_plant, sep = "_")
  stopifnot(!anyDuplicated(keys), setequal(keys, ids))
  time <- suppressWarnings(as.numeric(raw[-(1:4), 1]))
  ft <- matrix(suppressWarnings(as.numeric(as.matrix(raw[-(1:4), -1]))), ncol = 12)
  valid <- is.finite(time)
  ft <- ft[valid, match(ids, keys), drop = FALSE]
  time <- time[valid]
  ft <- ft[order(time), , drop = FALSE]
  time <- sort(time)
  stopifnot(all(time > 0), !anyDuplicated(time), all(is.finite(ft)))
  list(index = d, time = time, ft = ft)
}

analyse <- function(sp) {
  input <- read_data(sp)
  d <- input$index
  ft <- input$ft
  mu <- sapply(parameters, function(p) tapply(d[[p]], d$group, mean))
  sem <- sapply(parameters, function(p) tapply(d[[p]], d$group, se))
  p <- Fstat <- df2 <- matrix(NA_real_, 12, 5, dimnames = list(parameters, tests))
  pairs <- combn(groups, 2)
  pair_p <- matrix(NA_real_, 12, 6)
  effects <- data.frame(parameter = parameters, WS_MIX_minus_WS_NOI = mu[2, ] - mu[1, ],
                        CI95_low = NA_real_, CI95_high = NA_real_)

  # Separate one-way ANOVAs within WS and WW, then the balanced factorial ANOVA.
  for (j in seq_along(parameters)) {
    d$y <- d[[parameters[j]]]
    for (k in 1:2) {
      subset_data <- droplevels(d[d$regime == c("WS", "WW")[k], ])
      a <- anova(lm(y ~ treatments, data = subset_data))
      p[j, k] <- a[1, "Pr(>F)"]
      Fstat[j, k] <- a[1, "F value"]
      df2[j, k] <- a[2, "Df"]
    }
    a <- anova(lm(y ~ treatments * regime, data = d))
    p[j, 3:5] <- a[1:3, "Pr(>F)"]
    Fstat[j, 3:5] <- a[1:3, "F value"]
    df2[j, 3:5] <- a[4, "Df"]

    # Six pairwise contrasts using the factorial model's residual variance.
    delta <- mu[pairs[2, ], j] - mu[pairs[1, ], j]
    pair_p[j, ] <- 2 * pt(-abs(delta / sqrt(a[4, "Mean Sq"] * 2 / 3)), df = a[4, "Df"])
    ci <- t.test(d$y[d$group == "WS_MIX"], d$y[d$group == "WS_NOI"],
                 var.equal = TRUE)$conf.int
    effects[j, c("CI95_low", "CI95_high")] <- ci
  }

  # Holm across 12 indices within each ANOVA family; 72 tests for pairwise contrasts.
  p_holm <- apply(p, 2, p.adjust, method = "holm")
  pair_holm <- matrix(p.adjust(as.vector(pair_p), method = "holm"), nrow = 12)
  anova_table <- data.frame(parameter = rep(parameters, 5), label = rep(labels, 5),
                            test = rep(tests, each = 12), F = c(Fstat), df1 = 1,
                            df2 = c(df2), p_raw = c(p), p_Holm_12 = c(p_holm),
                            significance = stars(c(p_holm)))
  pairwise <- data.frame(parameter = rep(parameters, 6),
                         group1 = rep(pairs[1, ], each = 12), group2 = rep(pairs[2, ], each = 12),
                         p_raw = c(pair_p), p_Holm_72 = c(pair_holm))
  effects$p_raw <- p[, 1]
  effects$p_Holm_12 <- p_holm[, 1]

  # Supplementary table: means, SE, adjusted significance and grouping letters.
  tab <- matrix("", 9, 12, dimnames = list(NULL, labels))
  for (j in seq_along(parameters)) {
    lower <- upper <- rep("", 4)
    for (k in 1:2) {
      i <- (2 * k - 1):(2 * k)
      if (p_holm[j, k] < 0.05) lower[i[order(mu[i, j], decreasing = TRUE)]] <- c("a", "b")
    }
    if (any(pair_holm[j, ] < 0.05)) {
      pv <- matrix(1, 4, 4, dimnames = list(groups, groups))
      for (k in 1:6) pv[pairs[1, k], pairs[2, k]] <- pv[pairs[2, k], pairs[1, k]] <- pair_holm[j, k]
      ord <- names(sort(mu[, j], decreasing = TRUE))
      upper <- multcompLetters(pv[ord, ord], Letters = LETTERS)$Letters[groups]
    }
    letters <- paste0(lower, upper)
    tab[c(1, 2, 4, 5), j] <- sapply(1:4, function(i) {
      trimws(paste(mean_se(mu[i, j], sem[i, j]), letters[i]))
    })
    tab[c(3, 6:9), j] <- stars(p_holm[j, ])
  }
  tab <- data.frame(Row = c(groups[1:2], "1-way ANOVA (WS)", groups[3:4],
                            "1-way ANOVA (WW)", "2-way: Inoculation", "2-way: Water regime",
                            "2-way: Interaction"), tab, check.names = FALSE)

  # Curve summaries are descriptive only; no tests along the time axis.
  curve <- do.call(rbind, lapply(groups, function(g) {
    x <- ft[, d$group == g, drop = FALSE]
    data.frame(group = g, time_s = input$time, time_us = input$time * 1e6,
               mean = rowMeans(x), SE = apply(x, 1, se), n = ncol(x))
  }))

  # Source-data checks.
  qc <- data.frame(group = d$group, id_plant = d$id_plant, Fv_Fm = d$Fv_Fm,
                   Fv_Fm_from_Fo_Fm = 1 - d$Fo / d$Fm,
                   delta_FvFm_calculated = d$Fv_Fm - (1 - d$Fo / d$Fm),
                   Fm_index = d$Fm, Ft_curve_max = apply(ft, 2, max),
                   curve_peak_relative_error = apply(ft, 2, max) / d$Fm - 1,
                   ABS_minus_TR_minus_DI = d$ABS_RC - d$TRo_RC - d$DIo_RC)
  qc$flag <- with(qc, abs(delta_FvFm_calculated) > 0.002 |
                    abs(curve_peak_relative_error) > 0.02 | abs(ABS_minus_TR_minus_DI) > 0.02)

  list(tab = tab, tests = anova_table, pairwise = pairwise, effects = effects,
       qc = qc, curve = curve, mu = mu, sem = sem, p_holm = p_holm)
}

results <- setNames(lapply(species, analyse), species)

# Export tables, including p-values and ordinary 95% CIs for WS differences.
sheets <- list()
for (sp in species) {
  for (name in c("tab", "tests", "pairwise", "effects", "qc", "curve")) {
    filename <- paste(sp, name, sep = "_")
    sheets[[filename]] <- results[[sp]][[name]]
    write.csv(sheets[[filename]], file.path("results", paste0(filename, ".csv")), row.names = FALSE)
  }
}
write.xlsx(sheets, "results/OJIP_Holm_tables.xlsx", overwrite = TRUE)

# Figure 3: OJIP curves and radar plots.
plot_curve <- function(sp, r, tag) {
  par(mar = c(4.3, 4.7, 0.6, 0.8), xpd = FALSE)
  symbol <- if (sp == "tomato") 16 else 1
  alpha <- if (sp == "tomato") 0.20 else 0.33
  cr <- r$curve[r$curve$group %in% ws, ]
  ymax <- max(1800, ceiling(max(cr$mean + cr$SE) / 200) * 200)
  plot(NA, xlim = range(cr$time_us) * c(0.9, 1.08), ylim = c(0, ymax),
       log = "x", xlab = expression("Time [\u00b5s; log"[10]*" scale]"),
       ylab = expression("Fluorescence intensity F"[t]*" [A.U.]"),
       xaxt = "n", xaxs = "i", yaxs = "i", cex.lab = 1.05)
  axis(1, at = 10^(1:6), labels = parse(text = paste0("10^", 1:6)))
  for (g in ws) {
    z <- cr[cr$group == g, ]
    polygon(c(z$time_us, rev(z$time_us)), c(z$mean-z$SE, rev(z$mean+z$SE)),
            col = adjustcolor(col[g], alpha.f = alpha), border = NA)
  }
  for (g in ws) {
    z <- cr[cr$group == g, ]
    lines(z$time_us, z$mean, col = col[g], lwd = 1)
    points(z$time_us, z$mean, pch = symbol, col = col[g], cex = 0.48)
  }
  z <- cr[cr$group == ws[1], ]
  pooled <- (z$mean + cr$mean[cr$group == ws[2]]) / 2
  phase <- c(20, 300, 2000, 30000, z$time_us[which.max(pooled)])
  phase_y <- approx(z$time_us, pooled, xout = phase)$y
  text(phase, pmax(65, phase_y - ymax * 0.115), c("O", "K", "J", "I", "P"), cex = 1.05)
  mtext(tag, side = 3, line = -0.1, adj = 0, cex = 1.2)
}

plot_radar <- function(sp, r, tag) {
  par(mar = c(0.5, 0.4, 0.5, 0.4))
  symbol <- if (sp == "tomato") 16 else 1
  mx <- c(300, 2000, 1, 6, 2, 0.6, 2, 1.2, 0.6, 1, 1, if (sp == "tomato") 12 else 10)
  limits <- apply(r$mu[1:2, ] + r$sem[1:2, ], 2, max)
  mx[limits > mx] <- limits[limits > mx] * 1.05
  angle <- pi / 2 + 2 * pi * (0:11) / 12
  x <- cos(angle); y <- sin(angle)
  plot.new()
  plot.window(xlim = c(-1.36, 1.36), ylim = c(-1.25, 1.32), asp = 1)
  for (k in seq(0.2, 1, 0.2)) polygon(x*k, y*k, border = "gray88")
  segments(0, 0, x, y, col = "gray88")
  text(x*1.04, y*1.04, format(mx, digits = 3, trim = TRUE, scientific = FALSE), col = "gray60", cex = 0.65)
  for (i in 1:2) {
    v <- r$mu[i, ] / mx
    e <- r$sem[i, ] / mx
    polygon(x*v, y*v, border = col[ws[i]], lwd = 1.3)
    segments(x*(v-e), y*(v-e), x*(v+e), y*(v+e), col = col[ws[i]], lwd = 1.1)
    for (q in list(v-e, v+e)) {
      segments(x*q-y*0.019, y*q+x*0.019, x*q+y*0.019, y*q-x*0.019,
               col = col[ws[i]], lwd = 1.1)
    }
    points(x*v, y*v, pch = symbol, col = col[ws[i]], cex = 0.8)
  }
  sig <- stars(r$p_holm[, 1]); sig[sig == "ns"] <- ""
  text(x*1.22, y*1.22, labels, cex = 0.84)
  text(x*1.13, y*1.13, sig, cex = 1, font = 2)
  mtext(tag, side = 3, line = -0.15, adj = 0, cex = 1.2)
}

figure3 <- function() {
  layout(matrix(c(1, 1, 2, 3, 4, 4, 5, 5, 6, 7, 8, 8), ncol = 2, byrow = TRUE),
         heights = c(0.09, 1, 0.12, 0.09, 1, 0.12))
  for (sp in species) {
    par(mar = rep(0, 4)); plot.new()
    text(0.5, 0.5, paste("Fluorescence of WS", tools::toTitleCase(sp), "Plants"), cex = 1.25)
    plot_curve(sp, results[[sp]], if (sp == "tomato") "a)" else "c)")
    plot_radar(sp, results[[sp]], if (sp == "tomato") "b)" else "d)")
    par(mar = rep(0, 4)); plot.new()
    legend("center", legend = ws, col = col, pch = if (sp == "tomato") 16 else 1,
           lty = 1, bty = "n", horiz = TRUE, title = "Treatments", cex = 0.95)
  }
}

png("results/Fig3_Holm.png", width = 3300, height = 3300, res = 300)
figure3()
dev.off()
tiff("results/Fig3_Holm.tif", width = 6600, height = 6600, res = 600, compression = "lzw")
figure3()
dev.off()
