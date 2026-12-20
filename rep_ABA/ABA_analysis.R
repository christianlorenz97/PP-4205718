# Leaf ABA concentration in tomato and hemp

#install.packages("agricolae")

library(agricolae)
check_assumptions <- FALSE # TRUE to print checks and Welch tests

d <- read.csv("data/ABA.csv")
groups <- c("WW_NOI", "WW_MIX", "WS_NOI", "WS_MIX")
d$group <- factor(paste(d$regime, d$treatments, sep = "_"), levels = groups)
stages <- list(Tomato = c("100_90", "60_50", "20_10"),
               Hemp = c("100_90", "40_30", "10_0"))
stopifnot(nrow(d) == 60, all(is.finite(d$ABA)))
dir.create("outputs", showWarnings = FALSE)
means <- tests <- tukey <- data.frame()
sig <- function(p) ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "ns")))

# Analyse each species and sampling stage separately.
for (sp in names(stages)) for (stage in stages[[sp]]) {
  x <- droplevels(subset(d, species == sp & FTSW_class == stage))
  g <- levels(x$group)
  baseline <- stage == "100_90"
  stopifnot(all(table(x$group) == 3), length(g) == if (baseline) 2 else 4)
  meta <- data.frame(species = sp, FTSW_class = stage)
  s <- data.frame(meta, group = g, n = 3,
                  mean = as.numeric(tapply(x$ABA, x$group, mean)),
                  SE = as.numeric(tapply(x$ABA, x$group, sd))/sqrt(3),
                  lowercase = "", uppercase = "")

  # One-way ANOVA and Tukey HSD, within regime and across all groups.
  subsets <- if (baseline) list(Baseline = x) else
    list(All_groups = x, WW = subset(x, regime == "WW"), WS = subset(x, regime == "WS"))
  for (fam in names(subsets)) {
    z <- droplevels(subsets[[fam]])
    fit <- aov(ABA ~ group, data = z)
    a <- summary(fit)[[1]]
    p <- a[1, "Pr(>F)"]
    tests <- rbind(tests, data.frame(meta, family = fam, effect = "Group",
      df1 = a[1, "Df"], df2 = a[2, "Df"], F = a[1, "F value"], p = p))
    tk <- TukeyHSD(fit)$group
    tukey <- rbind(tukey, data.frame(meta, family = fam, contrast = rownames(tk),
      difference = tk[, "diff"], CI_low = tk[, "lwr"], CI_high = tk[, "upr"],
      p_Tukey = tk[, "p adj"], row.names = NULL))
    if (p < .05) {
      lab <- HSD.test(fit, "group", group = TRUE)$groups
      i <- match(rownames(lab), s$group)
      if (fam == "All_groups") {
        s$uppercase[i] <- toupper(lab$groups)
      } else s$lowercase[i] <- as.character(lab$groups)
    }
  }

  if (check_assumptions) {
    cat("\n", sp, stage, "\n")
    fit <- aov(ABA ~ group, data = x)
    print(shapiro.test(residuals(fit)))
    print(tapply(x$ABA, x$group, var))
    x$absdev <- abs(x$ABA - ave(x$ABA, x$group, FUN = median))
    print(summary(aov(absdev ~ group, data = x)))
    print(pairwise.t.test(x$ABA, x$group, pool.sd = FALSE, p.adjust.method = "holm"))
  }

  # Two-way ANOVA.
  if (!baseline) {
    a <- summary(aov(ABA ~ treatments * regime, data = x))[[1]]
    tests <- rbind(tests, data.frame(meta, family = "Factorial",
      effect = c("Inoculation", "Water_regime", "Interaction"),
      df1 = a[1:3, "Df"], df2 = a[4, "Df"], F = a[1:3, "F value"], p = a[1:3, "Pr(>F)"]))
  }
  means <- rbind(means, s)
}
tests$significance <- sig(tests$p)
write.csv(means, "outputs/Table_S7_means.csv", row.names = FALSE)
write.csv(tests, "outputs/ANOVA.csv", row.names = FALSE)
write.csv(tukey, "outputs/Tukey_HSD.csv", row.names = FALSE)

# Figure 4: means and SE only, no individual sampling points.
cols <- setNames(c("#00B4DC", "#FFFF00", "#006581", "#FFBF26"), groups)
plot_aba <- function() {
  par(mfrow = c(1, 2), mar = c(6.6, 4.7, 3, 1), mgp = c(2.6, .7, 0), xpd = FALSE)
  for (sp in names(stages)) {
    plot(NA, xlim = c(-.58, 2.58), ylim = c(0, 185), xaxs = "i", yaxs = "i",
         xlab = "FTSW class", ylab = expression(ABA~(mu*g~g^{-1}~leaf~DW)),
         xaxt = "n", yaxt = "n", main = paste(sp, "leaf ABA content"), cex.main = 1.1)
    axis(1, at = 0:2, labels = paste0(gsub("_", "-", stages[[sp]]), "%"))
    axis(2, at = c(0, 50, 100, 150), las = 1)
    mtext(if (sp == "Tomato") "a)" else "b)", side = 3, adj = 0, line = 1, font = 2)
    for (i in seq_along(stages[[sp]])) {
      st <- stages[[sp]][i]
      s <- subset(means, species == sp & FTSW_class == st)
      n <- nrow(s); width <- if (n == 2) .42 else .21
      xx <- i-1 + (seq_len(n)-(n+1)/2)*width
      rect(xx-width/2, 0, xx+width/2, s$mean, col = cols[s$group], border = "black")
      if (sp == "Hemp") rect(xx-width/2, 0, xx+width/2, s$mean, density = 16, angle = 55, col = adjustcolor("black", .35), border = "black")
      arrows(xx, s$mean-s$SE, xx, s$mean+s$SE, angle = 90, code = 3, length = .035)
      lab <- if (n == 4) s$uppercase else s$lowercase
      text(xx, s$mean+s$SE+3, lab, pos = 3, cex = .85)
      p <- subset(tests, species == sp & FTSW_class == st & family %in% c("Baseline", "All_groups"))$p
      # Leave a separate tier above the Tukey letters for the ANOVA bracket.
      y <- max(s$mean+s$SE) + if (any(nzchar(lab))) 22 else 12
      a <- min(xx)-width/2; b <- max(xx)+width/2
      lines(c(a,a,b,b), c(y-4,y,y,y-4)); text(i-1, y+2, sig(p), pos = 3, cex = .85)
    }
    # Legend below x-axis; coloured swatches and diagonal lines for hemp.
    lg <- c("WS_NOI", "WS_MIX", "WW_NOI", "WW_MIX")
    legend("bottom", inset = c(0, -.27), legend = gsub("_", "-", lg), fill = cols[lg],
           horiz = TRUE, bty = "n", cex = .72, xpd = NA)
    if (sp == "Hemp") legend("bottom", inset = c(0, -.27), legend = gsub("_", "-", lg),
           fill = "black", density = 16, angle = 55, horiz = TRUE, bty = "n", cex = .72, xpd = NA)
  }
}
tiff("outputs/Figure4.tif", width = 10.5, height = 5.3, units = "in", res = 600, compression = "lzw")
plot_aba(); dev.off()
