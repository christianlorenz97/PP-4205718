library(readxl)
library(lmerTest)
library(emmeans)
library(multcompView)
library(officer)
library(flextable)

options(contrasts = c("contr.sum", "contr.poly"))
dir.create("output", showWarnings = FALSE)
trts <- c("NOI", "MIX", "CC7", "PK18")
stages <- c("T0", "T1", "T2")
metrics <- c(stages, "dry_weight")
stars <- function(p) ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "ns")))

summaries <- tests <- lmm <- posthoc <- list()

# One-way ANOVA and Tukey HSD
compare <- function(d, y) {
  fit <- aov(reformulate("group", response = y), data = d)
  p <- summary(fit)[[1]][1, "Pr(>F)"]
  tk <- TukeyHSD(fit)$group
  means <- sort(tapply(d[[y]], d$group, mean), decreasing = TRUE)
  cl <- setNames(rep("", length(means)), names(means))
  if (p < .05) {
    mat <- matrix(1, length(means), length(means), dimnames = list(names(means), names(means)))
    pairs <- strsplit(rownames(tk), "-", fixed = TRUE)
    for (i in seq_along(pairs)) {
      a <- pairs[[i]][1]; b <- pairs[[i]][2]
      mat[a, b] <- mat[b, a] <- tk[i, "p adj"]
    }
    cl <- multcompLetters(mat)$Letters
  }
  list(p = p, letters = cl)
}

for (sp in c("tomato", "hemp")) {
  d <- as.data.frame(read_excel(file.path("data", paste0(sp, ".xlsx"))))
  height <- if (sp == "tomato") c("FTSW100_90", "FTSW60_50", "FTSW20_10") else
    c("FTSW100_90", "FTSW40_30", "FTSW10_0")
  names(d)[match(height, names(d))] <- stages
  d$regime <- factor(d$regime, levels = c("WS", "WW"))
  d$treatments <- factor(d$treatments, levels = trts)
  d$id_plant <- factor(d$id_plant)
  d$group <- factor(paste(d$regime, d$treatments, sep = "_"))

  # Separate comparisons at each sampling stage and at harvest.
  for (y in metrics) {
    all_groups <- compare(d, y)
    for (r in c("WS", "WW")) {
      x <- droplevels(d[d$regime == r, ])
      within <- compare(x, y)
      tests[[length(tests) + 1]] <- data.frame(species = sp, metric = y,
        scope = r, effect = "group", p = within$p)
      for (g in levels(x$group)) {
        v <- x[x$group == g, y]
        summaries[[length(summaries) + 1]] <- data.frame(species = sp,
          metric = y, group = g, mean = mean(v), SE = sd(v) / sqrt(length(v)),
          lowercase = unname(within$letters[g]),
          uppercase = toupper(unname(all_groups$letters[g])))
      }
    }
    a <- anova(lm(reformulate("regime * treatments", response = y), data = d))
    tests[[length(tests) + 1]] <- data.frame(species = sp, metric = y,
      scope = "factorial", effect = c("Regime", "Treatment", "Interaction"),
      p = a[1:3, "Pr(>F)"])
  }

  # Repeated measurements of height on the same plants.
  long <- reshape(d, varying = stages, v.names = "height", timevar = "stage",
                  times = stages, idvar = "id_plant", direction = "long")
  long$stage <- factor(long$stage, levels = stages)
  fit <- lmer(height ~ regime * treatments * stage + (1 | id_plant), data = long)
  a <- anova(fit, type = 3, ddf = "Satterthwaite")
  labels <- c(regime = "Regime", treatments = "Treatment", stage = "Stage",
    `regime:treatments` = "Regime × Treatment", `regime:stage` = "Regime × Stage",
    `treatments:stage` = "Treatment × Stage",
    `regime:treatments:stage` = "Regime × Treatment × Stage")
  lmm[[length(lmm) + 1]] <- data.frame(species = sp,
    effect = unname(labels[rownames(a)]), df1 = a$NumDF, df2 = a$DenDF,
    F = a[["F value"]], p = a[["Pr(>F)"]])
  em <- emmeans(fit, ~ stage | regime * treatments, lmer.df = "satterthwaite")
  posthoc[[length(posthoc) + 1]] <- data.frame(species = sp,
    as.data.frame(summary(pairs(em, reverse = TRUE, adjust = "tukey"), infer = c(TRUE, TRUE))))
}

s <- do.call(rbind, summaries)
a <- do.call(rbind, tests); a$significance <- stars(a$p)
l <- do.call(rbind, lmm); l$significance <- stars(l$p)
write.csv(do.call(rbind, posthoc), "output/LMM_posthoc.csv", row.names = FALSE)

stage_labels <- list(tomato = c("100-90", "60-50", "20-10"),
                     hemp = c("100-90", "40-30", "10-0"))
get_values <- function(sp, y, groups) {
  z <- subset(s, species == sp & metric == y)
  z[match(groups, z$group), ]
}
get_test <- function(sp, y, r, e = "group") {
  a$significance[a$species == sp & a$metric == y & a$scope == r & a$effect == e]
}

# Figure 5
cols <- c("#006B88", "#FFC329", "#008C00", "#FF7100")
ws <- paste0("WS_", trts)
bar <- function(x, y, w, fill, hatch) {
  rect(x-w/2, 0, x+w/2, y, col = fill, border = "black")
  if (hatch) rect(x-w/2, 0, x+w/2, y, density = 16, angle = 45,
                  col = "black", border = NA)
}
panel <- function(sp, height, letter) {
  hemp <- sp == "hemp"
  ys <- if (height) stages else "dry_weight"
  upper <- if (height) if (hemp) 138 else 65 else if (hemp) 11 else 6.4
  par(mar = c(4, 4.4, 1.2, 1), mgp = c(2.6, .7, 0))
  plot(NA, xlim = if (height) c(.5, 3.5) else c(.4, 4.6), ylim = c(0, upper),
       xaxs = "i", yaxs = "i", xaxt = "n", xlab = if (height) "FTSW" else "Treatments",
       ylab = if (height) "Height [cm]" else "DW [g]", bty = "o")
  axis(1, at = if (height) 1:3 else 1:4, labels = if (height)
    paste0("[", sub("-", "%–", stage_labels[[sp]]), "%]") else ws, cex.axis = .85)
  mtext(paste0(letter, ")"), side = 3, adj = 0, line = .25)
  for (k in seq_along(ys)) {
    z <- get_values(sp, ys[k], ws)
    x <- if (height) k + (1:4 - 2.5)*.225 else 1:4
    w <- if (height) .225 else .8
    for (j in 1:4) bar(x[j], z$mean[j], w, cols[j], hemp)
    arrows(x, z$mean-z$SE, x, z$mean+z$SE, angle = 90, code = 3, length = .035)
    text(x, z$mean+z$SE+.018*upper, z$lowercase, cex = .95)
    p <- get_test(sp, ys[k], "WS")
    if (height) {
      y <- max(z$mean+z$SE)+.075*upper
      lines(c(x[1]-.1, x[1]-.1, x[4]+.1, x[4]+.1),
            c(y-.02*upper, y, y, y-.02*upper))
      text(k, y+.018*upper, p, cex = .9)
    } else text(4.48, .98*upper, p, adj = c(1, 1), cex = .95)
  }
}

tiff("output/Fig5.tif", width = 11, height = 11.75, units = "in", res = 300,
     compression = "lzw", pointsize = 12)
layout(matrix(c(1,1,2,3,4,4,5,5,6,7,8,8), ncol = 2, byrow = TRUE),
       heights = c(.35,4.6,.6,.35,4.6,.6))
for (i in 1:2) {
  sp <- c("tomato", "hemp")[i]
  par(mar = rep(0, 4)); plot.new()
  text(.5,.5,paste("WS", tools::toTitleCase(sp), "Plants Biometrics"), cex = 1.15)
  panel(sp, TRUE, letters[2*i-1]); panel(sp, FALSE, letters[2*i])
  par(mar = rep(0, 4)); plot.new(); plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
  for (j in 1:4) {
    x <- .17+(j-1)*.19
    rect(x, .32, x+.035, .68, col = cols[j], border = "black")
    if (sp == "hemp") rect(x, .32, x+.035, .68, density = 16, angle = 45, col = "black", border = NA)
    text(x+.045, .5, ws[j], adj = 0, cex = .9)
  }
}
dev.off()

# Table S8
make_table <- function(sp) {
  # The first two columns identify the treatment or ANOVA term.
  d <- data.frame(block = rep("", 30), treatment = rep("", 30),
                  T0 = rep("", 30), T1 = rep("", 30), T2 = rep("", 30))
  superscripts <- matrix("", 30, 3)
  d[1, 1] <- paste(tools::toTitleCase(sp), "Experiment")
  d[2, 1] <- "Treatments"; d[2, 3] <- "Height [cm]"
  d[3, 3:5] <- as.list(paste0("FTSW", stage_labels[[sp]]))
  d[17, 1] <- "Treatments"; d[17, 3] <- "Plant DW [g]"
  for (k in seq_along(metrics)) {
    y <- metrics[k]; h <- k <= 3; j <- if (h) k+2 else 3
    for (r in c("WS", "WW")) {
      first <- if (h) if (r == "WS") 4 else 9 else if (r == "WS") 18 else 23
      rows <- first + 0:3
      z <- get_values(sp, y, paste0(r,"_",trts))
      d[rows, 1] <- z$group
      d[rows, j] <- if (h) sprintf("%.0f ± %.0f", z$mean, z$SE) else sprintf("%.1f ± %.1f", z$mean, z$SE)
      superscripts[rows, j-2] <- paste0(z$lowercase, z$uppercase)
      d[first+4, 1] <- "1-way aov"
      d[first+4, j] <- get_test(sp, y, r)
    }
    rows <- if (h) 14:16 else 28:30
    d[rows[1],1] <- "2-way aov"
    d[rows,2] <- c("Treatments", "Regime", "Interaction")
    d[rows,j] <- vapply(c("Treatment", "Regime", "Interaction"), function(e)
      get_test(sp, y, "factorial", e), character(1))
  }
  ft <- flextable(d)
  ft <- delete_part(ft, part = "header")
  for (j in 3:5) ft <- compose(ft, j = j, value = as_paragraph(
    as_chunk(d[[j]]), as_sup(superscripts[,j-2])))
  ft <- merge_at(ft, i = 1, j = 1:5)
  ft <- merge_at(ft, i = 2:3, j = 1:2)
  ft <- merge_at(ft, i = 2, j = 3:5)
  for (i in c(4:13,17:27)) ft <- merge_at(ft, i = i, j = 1:2)
  for (i in 17:30) ft <- merge_at(ft, i = i, j = 3:5)
  ft <- merge_at(ft, i = 14:16, j = 1)
  ft <- merge_at(ft, i = 28:30, j = 1)
  ft <- border_remove(ft)
  ft <- hline_top(ft, border = fp_border(width = 1.6), part = "body")
  ft <- hline(ft, i = c(1,3,16,17,30), border = fp_border(width = 1.5))
  ft <- hline(ft, i = c(7,8,12,13,21,22,26,27), border = fp_border(width = .6))
  ft <- bold(ft, i = c(1:3,17), bold = TRUE, part = "body")
  ft <- font(ft, fontname = "Times New Roman", part = "all")
  ft <- fontsize(ft, size = 10, part = "all")
  ft <- align(ft, align = "center", part = "all")
  ft <- valign(ft, valign = "center", part = "all")
  ft <- padding(ft, padding = 0, part = "all")
  ft <- width(ft, j = 1:5, width = c(.85, .95, 1.6, 1.6, 1.6))
  set_table_properties(ft, layout = "fixed", align = "center")
}
make_lmm <- function(sp) {
  order <- c("Treatment", "Regime", "Stage", "Regime × Treatment", "Treatment × Stage",
             "Regime × Stage", "Regime × Treatment × Stage")
  z <- subset(l, species == sp); z <- z[match(order, z$effect), ]
  d <- data.frame(Effect = z$effect, F = sprintf("%.2f (%.0f, %.0f)", z$F, z$df1, z$df2),
                  p = paste(ifelse(z$p < .001, "<0.001", sprintf("%.4f", z$p)), z$significance))
  ft <- flextable(d)
  ft <- set_header_labels(ft, Effect = "Fixed effect", F = "F (df₁, df₂)", p = "p")
  ft <- theme_box(ft)
  ft <- font(ft, fontname = "Times New Roman", part = "all")
  ft <- fontsize(ft, size = 10, part = "all")
  ft <- align(ft, align = "center", part = "all")
  ft <- padding(ft, padding = 0, part = "all")
  ft <- width(ft, j = 1:3, width = c(3.65, 1.45, 1.5))
  set_table_properties(ft, layout = "fixed", align = "center")
}

caption <- paste("Height and whole-plant dry weight (DW) of tomato and hemp plants (n = 6 per treatment).",
  "Values are mean ± SE. See Fig. 5 for WS treatments. Lowercase letters indicate significant Tukey HSD differences",
  "within each water regime; capital letters indicate differences among all eight treatment combinations within each sampling stage or for DW (p < 0.05).",
  "Letters are reported only after a significant corresponding one-way ANOVA. Two-way ANOVA and repeated-measures LMM results are reported separately.",
  "***, ** and * indicate p < 0.001, p < 0.01 and p < 0.05; ns, non-significant. FTSW classes denote corresponding sampling stages in WW plants.")
normal <- fp_text(font.family = "Times New Roman", font.size = 10)
bold_text <- fp_text(font.family = "Times New Roman", font.size = 10, bold = TRUE)
doc <- read_docx()
doc <- body_set_default_section(doc, prop_section(page_size = page_size(width = 8.27, height = 11.69),
  page_margins = page_mar(top = .65, bottom = .65, left = .77, right = .77)))
for (sp in c("tomato", "hemp")) {
  if (sp == "hemp") doc <- body_add_break(doc)
  doc <- body_add_fpar(doc, fpar(ftext(if (sp == "tomato") "Table S8. " else "Table S8 (continued). ", bold_text),
    ftext(if (sp == "tomato") caption else "Hemp experiment. See preceding page for definitions and statistical notation.", normal)))
  doc <- body_add_flextable(doc, make_table(sp))
  doc <- body_add_fpar(doc, fpar(ftext("Repeated-measures LMM – plant height", bold_text)))
  doc <- body_add_flextable(doc, make_lmm(sp))
}
print(doc, target = "output/Table_S8.docx")
