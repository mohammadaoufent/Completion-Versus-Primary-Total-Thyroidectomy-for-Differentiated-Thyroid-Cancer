###############################################################################
#  Code S1 - Completion (CT) versus primary total thyroidectomy (TT) for
#  differentiated thyroid cancer: systematic review and meta-analysis
#  PROSPERO CRD420261384963 - revised analysis (Head & Neck, HED-26-02121)
#
#  Reproduces every pooled estimate, sensitivity, subgroup and leave-one-out
#  analysis and figure in the revised article and Supporting Information.
#
#  Requirements: R >= 4.2; packages metafor (>= 4.0), lme4, readxl
#  Input : Data_S1_analysis_dataset_CT_vs_TT.xlsx (same folder as this script)
#  Output: folder "outputs" with results.csv, leave_one_out.csv,
#          absolute_effects.csv and forest plots (PDF + 600-dpi PNG)
#
#  Effect measure : odds ratio (OR < 1 favours completion thyroidectomy)
#  Primary model  : DerSimonian-Laird random effects with the MODIFIED
#                   Hartung-Knapp interval (Jackson et al. 2017; metafor
#                   test = "adhoc"), which never yields an interval narrower
#                   than the DL Wald interval. When tau^2 = 0 the standard
#                   HK interval can be too narrow, so the modified interval
#                   is primary for all outcomes.
#  Zero cells     : 0.5 added to studies with a zero cell; double-zero
#                   studies excluded from the OR and kept in the risk-
#                   difference analysis.
###############################################################################

suppressPackageStartupMessages({
  library(metafor)
  library(readxl)
  library(lme4)
})

## 0. Paths --------------------------------------------------------------------
data_file <- "Data_S1_analysis_dataset_CT_vs_TT.xlsx"
out_dir   <- "outputs"
dir.create(out_dir, showWarnings = FALSE)

## 1. Data ---------------------------------------------------------------------
# set: Main      = main analysis (DTC in both arms)
#      LobSubset = hemithyroidectomy subset of Lenschow 2019 (lobectomy subgroup only)
#      Recurrence= completion mainly for recurrent disease (Ito 2014, Donatini 2016,
#                  Eroglu 1998 all completions)
#      NonDTC    = comparator (or completion arm) not restricted to DTC
#      Registry  = national registry, not DTC-specific (Brauer 2021, NSQIP)
#      Definition= non-protocol outcome definition
#      Swap      = overlapping cohort used in swap analyses (Gulcelik 2012, Erdem 2003: Gulcelik 2018; Issa 2024: Toraih 2024)
#      Secondary = secondary-source counts
dat <- as.data.frame(read_excel(data_file, sheet = "Analysis_dataset"))
res_mal <- as.data.frame(read_excel(data_file, sheet = "Residual_malignancy"))

outcomes <- c(
  Transient_hypopara = "Transient hypoparathyroidism",
  Permanent_hypopara = "Permanent hypoparathyroidism",
  Transient_RLN      = "Transient RLN palsy",
  Permanent_RLN      = "Permanent RLN palsy",
  Haematoma          = "Haematoma / reoperation for bleeding",
  Wound_infection    = "Wound infection")

## 2. Helpers --------------------------------------------------------------------
es_or <- function(d) escalc("OR", ai = ev_ct, n1i = n_ct, ci = ev_tt, n2i = n_tt,
                            data = d, add = 0.5, to = "only0", drop00 = TRUE,
                            slab = study)

fit <- function(d, method = "DL", test = "adhoc") {
  es <- es_or(d)
  if (sum(!is.na(es$yi)) < 2) return(NULL)
  rma(yi, vi, data = es, method = method, test = test)
}

summ <- function(m, outcome, analysis) {
  if (is.null(m)) return(NULL)
  p <- predict(m, transf = exp)
  data.frame(outcome = outcome, analysis = analysis, k = m$k,
             OR = p$pred, LCL = p$ci.lb, UCL = p$ci.ub,
             PI_low = if (m$k > 2) p$pi.lb else NA, PI_up = if (m$k > 2) p$pi.ub else NA,
             p = m$pval, I2 = m$I2, tau2 = m$tau2, Q = m$QE, Q_p = m$QEp,
             stringsAsFactors = FALSE)
}

safe <- function(expr) tryCatch(expr, error = function(e) { message("  skipped: ", conditionMessage(e)); NULL })

res <- list(); loo <- list(); absx <- list()
add <- function(x) if (!is.null(x)) res[[length(res) + 1]] <<- x

## 3. Analyses per outcome ------------------------------------------------------
for (o in names(outcomes)) {
  lab   <- outcomes[[o]]
  d_all <- dat[dat$outcome == o, ]
  d_main <- d_all[d_all$set == "Main", ]
  m <- fit(d_main); if (is.null(m)) next

  # 3.1 Primary analysis (modified HK)
  add(summ(m, lab, "PRIMARY: DL + modified Hartung-Knapp"))

  # 3.2 Estimator / interval sensitivity
  add(summ(safe(fit(d_main, test = "knha")), lab, "Standard Hartung-Knapp (as originally reported)"))
  add(summ(safe(fit(d_main, test = "z")),    lab, "DL, Wald (z) interval"))
  add(summ(safe(fit(d_main, method = "REML")), lab, "REML + modified Hartung-Knapp"))
  mh <- safe(rma.mh(ai = ev_ct, n1i = n_ct, ci = ev_tt, n2i = n_tt, data = d_main, measure = "OR"))
  if (!is.null(mh)) add(data.frame(outcome = lab, analysis = "Mantel-Haenszel fixed effect",
                                   k = mh$k, OR = exp(mh$b[1]), LCL = exp(mh$ci.lb), UCL = exp(mh$ci.ub),
                                   PI_low = NA, PI_up = NA, p = mh$pval, I2 = mh$I2, tau2 = NA,
                                   Q = mh$QE, Q_p = mh$QEp))
  # Rare-event sensitivity: one-stage binomial-normal GLMM without continuity correction
  gm <- safe(rma.glmm(measure = "OR", ai = ev_ct, n1i = n_ct, ci = ev_tt, n2i = n_tt, data = d_main,
                      model = "UM.FS", method = "ML"))
  if (!is.null(gm)) { pg0 <- predict(gm, transf = exp)
    add(data.frame(outcome = lab, analysis = "Binomial-normal GLMM (fixed study effects, ML; no continuity correction)",
                   k = gm$k, OR = pg0$pred, LCL = pg0$ci.lb, UCL = pg0$ci.ub, PI_low = NA, PI_up = NA,
                   p = gm$pval, I2 = gm$I2, tau2 = gm$tau2, Q = gm$QE.Wld, Q_p = gm$QEp.Wld)) }

  # 3.3 Risk difference including double-zero studies
  rd_es <- escalc("RD", ai = ev_ct, n1i = n_ct, ci = ev_tt, n2i = n_tt, data = d_main,
                  add = 0.5, to = "only0", drop00 = FALSE)
  rd <- safe(rma(yi, vi, data = rd_es, method = "DL", test = "adhoc"))
  if (!is.null(rd)) add(data.frame(outcome = lab, analysis = "Risk difference incl. double-zero (x100 = %)",
                                   k = rd$k, OR = rd$b[1], LCL = rd$ci.lb, UCL = rd$ci.ub,
                                   PI_low = NA, PI_up = NA, p = rd$pval, I2 = rd$I2, tau2 = rd$tau2,
                                   Q = rd$QE, Q_p = rd$QEp))

  # 3.4 Absolute effects: pooled OR applied to crude TT risk of main studies
  p0 <- sum(d_main$ev_tt) / sum(d_main$n_tt)
  pr <- predict(m, transf = exp)
  conv <- function(or) 1000 * (or * p0 / (1 - p0 + or * p0) - p0)
  p0m <- median(d_main$ev_tt / d_main$n_tt)   # sensitivity: median study-level TT risk (GRADE)
  convm <- function(or) 1000 * (or * p0m / (1 - p0m + or * p0m) - p0m)
  absx[[o]] <- data.frame(outcome = lab, risk_TT_per1000 = 1000 * p0,
                          diff_per1000 = conv(pr$pred), diff_low = conv(pr$ci.lb), diff_up = conv(pr$ci.ub),
                          median_risk_TT_per1000 = 1000 * p0m, diff_median = convm(pr$pred),
                          diff_median_low = convm(pr$ci.lb), diff_median_up = convm(pr$ci.ub))

  # 3.5 Data-set sensitivity analyses (each set added separately)
  for (s in c("Recurrence", "NonDTC", "Registry", "Definition", "Secondary")) {
    ds <- d_all[d_all$set == s, ]
    if (nrow(ds) == 0) next
    base <- d_main
    if (s == "Recurrence") base <- base[base$study != "Eroglu 1998 (planned CT)", ]  # replaced by all-CT row
    if (s == "Definition") base <- base[!base$study %in% sub(" \\(.*", "", ds$study), ]
    if (s == "Secondary")  base <- base[!base$study %in% sub(" \\(.*", "", ds$study), ]
    add(summ(safe(fit(rbind(base, ds))), lab, paste("Main +", s, "datasets:", paste(ds$study, collapse = "; "))))
    if (s == "Recurrence") {   # own pooled estimate for completion for recurrence (Reviewer 1, comment 5)
      own <- ds[ds$study %in% c("Ito 2014", "Donatini 2016"), ]
      mo <- safe(fit(own))
      if (!is.null(mo)) add(summ(mo, lab, "Completion for recurrent disease only (Ito 2014, Donatini 2016)"))
      else if (nrow(own) == 1) add(data.frame(outcome = lab, analysis = paste("Completion for recurrent disease only: single study,", own$study),
                                              k = 1, OR = NA, LCL = NA, UCL = NA, PI_low = NA, PI_up = NA,
                                              p = NA, I2 = NA, tau2 = NA, Q = NA, Q_p = NA))
    }
  }
  add(summ(safe(fit(d_main[d_main$abstract_only == 0 & !is.na(d_main$nos) & d_main$nos >= 5, ])),
           lab, "Excluding conference abstracts and NOS < 5"))
  add(summ(safe(fit(d_main[d_main$abstract_only == 0, ])), lab, "Excluding conference abstracts"))
  add(summ(safe(fit(d_main[d_main$study != "Lenschow 2019", ])), lab, "Excluding Lenschow 2019 (short-term outcomes only)"))
  add(summ(safe(fit(d_main[d_main$study != "Ansart 2025", ])), lab, "Excluding Ansart 2025 (propensity-matched comparator)"))
  cnd_free <- c("Unlu 2022", "Dedhia 2020", "Giordano 2021", "Park 2019", "Sena 2019")
  add(summ(safe(fit(d_main[d_main$study %in% c(cnd_free, "Ansart 2025"), ])), lab,
           "Studies without CND in either arm or matched on lymph node dissection"))
  for (sw in c("Gulcelik 2012 (swap)", "Erdem 2003 (swap)")) {
    if (sw %in% d_all$study && "Gulcelik 2018" %in% d_main$study)
      add(summ(safe(fit(rbind(d_main[d_main$study != "Gulcelik 2018", ], d_all[d_all$study == sw, ]))),
               lab, paste("Gulcelik 2018 replaced by", sw)))
  }
  if ("Issa 2024 (swap)" %in% d_all$study && "Toraih 2024 (institutional cohort)" %in% d_main$study)   # overlapping Tulane cohorts
    add(summ(safe(fit(rbind(d_main[d_main$study != "Toraih 2024 (institutional cohort)", ], d_all[d_all$study == "Issa 2024 (swap)", ]))),
             lab, "Toraih 2024 replaced by Issa 2024 (overlapping institutional cohort)"))
  add(summ(safe(fit(d_main[d_main$study != "Tan 2002", ])), lab,
           if (o == "Permanent_RLN") "Excluding Tan 2002 (neither arm restricted to DTC; deliberate nerve sacrifice)"
           else "Excluding Tan 2002 (neither arm restricted to DTC)"))

  # 3.6 Subgroups. Lobectomy/hemithyroidectomy subgroup uses the hemithyroidectomy
  #     subset of Lenschow 2019. Between-group test: DL meta-regression (z test);
  #     levels with fewer than 2 informative studies are not tested.
  d_sg <- rbind(d_main[d_main$study != "Lenschow 2019", ], d_all[d_all$set == "LobSubset", ])
  for (sg in c("initial_op", "ct_indication", "timing")) {
    ds <- d_sg[!d_sg[[sg]] %in% c("NR", "NC"), ]
    es <- es_or(ds); es <- es[!is.na(es$yi), ]
    tab <- table(es[[sg]])
    if (length(tab) < 2 || any(tab < 2)) { message("Subgroup ", sg, " (", lab, "): not tested"); next }
    for (lv in names(tab)) {
      mlv <- safe(fit(ds[ds[[sg]] == lv, ], test = if (tab[[lv]] >= 3) "adhoc" else "z"))
      add(summ(mlv, lab, paste0("Subgroup [", sg, "]: ", lv)))
      if (sg == "initial_op" && lv == "Lobectomy/hemi") {   # per-nerve-at-risk rates (Reviewer 1, comment 2)
        dl <- ds[ds[[sg]] == lv & !(ds$ev_ct == 0 & ds$ev_tt == 0), ]
        add(data.frame(outcome = lab, analysis = sprintf(
          "Lobectomy subgroup crude rates: CT %d/%d per patient (= per nerve at risk); TT %d/%d per patient, %d/%d per nerve at risk",
          sum(dl$ev_ct), sum(dl$n_ct), sum(dl$ev_tt), sum(dl$n_tt), sum(dl$ev_tt), 2 * sum(dl$n_tt)),
          k = nrow(dl), OR = NA, LCL = NA, UCL = NA, PI_low = NA, PI_up = NA, p = NA, I2 = NA, tau2 = NA, Q = NA, Q_p = NA))
        if (o %in% c("Transient_RLN", "Permanent_RLN")) {   # pooled per nerve at risk: TT denominator doubled,
          dn <- ds[ds[[sg]] == lv, ]; dn$n_tt <- 2 * dn$n_tt # nerves treated as independent (exploratory)
          add(summ(safe(fit(dn)), lab, "Lobectomy subgroup, per nerve at risk (TT denominator doubled)"))
        }
      }
    }
    mr <- safe(rma(yi, vi, mods = ~ factor(es[[sg]]), data = es, method = "DL", test = "z"))
    if (!is.null(mr)) add(data.frame(outcome = lab, analysis = paste0("Test for subgroup differences [", sg, "]"),
                                     k = mr$k, OR = NA, LCL = NA, UCL = NA, PI_low = NA, PI_up = NA,
                                     p = mr$QMp, I2 = NA, tau2 = NA, Q = mr$QM, Q_p = mr$QMp))
  }

  # 3.7 Leave-one-out (every study, including the heaviest; Reviewer 1, minor 1)
  w <- weights(m)
  for (s in names(w)) {
    ml <- safe(fit(d_main[d_main$study != s, ]))
    if (is.null(ml)) next
    pl <- predict(ml, transf = exp)
    loo[[length(loo) + 1]] <- data.frame(outcome = lab, omitted = s, weight_pct = as.numeric(w[[s]]), k = ml$k,
                                          OR = pl$pred, LCL = pl$ci.lb, UCL = pl$ci.ub,
                                          OR_standardHK_LCL = exp(fit(d_main[d_main$study != s, ], test = "knha")$ci.lb),
                                          OR_standardHK_UCL = exp(fit(d_main[d_main$study != s, ], test = "knha")$ci.ub),
                                          I2 = ml$I2, row.names = NULL)
  }

  # 3.8 Small-study effects (k >= 10)
  if (m$k >= 10) {
    eg <- regtest(fit(d_main, test = "z"), model = "lm", predictor = "sei")   # classic (unweighted-intercept) Egger regression
    add(data.frame(outcome = lab, analysis = "Egger regression test (classic, linear model)", k = m$k, OR = NA, LCL = NA, UCL = NA,
                   PI_low = NA, PI_up = NA, p = eg$pval, I2 = NA, tau2 = NA, Q = NA, Q_p = NA))
    tf <- safe(trimfill(fit(d_main, test = "z")))
    if (!is.null(tf)) {
      ptf <- predict(tf, transf = exp)
      add(data.frame(outcome = lab, analysis = paste0("Trim-and-fill (", tf$k0, " studies imputed; DL z)"),
                     k = tf$k, OR = ptf$pred, LCL = ptf$ci.lb, UCL = ptf$ci.ub, PI_low = NA, PI_up = NA,
                     p = tf$pval, I2 = tf$I2, tau2 = tf$tau2, Q = NA, Q_p = NA))
    }
    pdf(file.path(out_dir, paste0("Funnel_", o, ".pdf")), width = 7, height = 6)
    funnel(fit(d_main, test = "z"), atransf = exp, xlab = "Odds ratio (log scale)"); title(lab); dev.off()
  }
}

## 4. Adjusted estimates (generic inverse variance) ----------------------------
adj <- data.frame(
  outcome = c(rep("Transient hypoparathyroidism", 3), rep("Permanent hypoparathyroidism", 2)),
  study   = c("Wang 2016", "Giordano 2021", "Bumber 2020", "Giordano 2021", "Bumber 2020"),
  aOR = c(0.829, 0.482, 0.676, 0.493, 2.613),
  lo  = c(0.335, 0.291, 0.374, 0.215, 0.817),
  hi  = c(2.050, 0.798, 1.223, 1.128, 8.355))
adj$yi <- log(adj$aOR); adj$sei <- (log(adj$hi) - log(adj$lo)) / (2 * qnorm(0.975))
for (o in unique(adj$outcome)) {
  a <- adj[adj$outcome == o, ]
  ma <- rma(yi, sei = sei, data = a, method = "DL", test = if (nrow(a) >= 3) "adhoc" else "z")
  add(summ(ma, o, "Adjusted ORs pooled (generic inverse variance)"))
}

## 5. Residual malignancy in completion specimens (random-intercept logistic) -
gl <- rma.glmm(measure = "PLO", xi = residual_events, ni = n_completion, data = res_mal, method = "ML")
pg <- predict(gl, transf = transf.ilogit)
add(data.frame(outcome = "Residual malignancy (proportion)", analysis = "GLMM random intercept (logit)",
               k = gl$k, OR = pg$pred, LCL = pg$ci.lb, UCL = pg$ci.ub, PI_low = pg$pi.lb, PI_up = pg$pi.ub,
               p = NA, I2 = gl$I2, tau2 = gl$tau2, Q = NA, Q_p = NA))
ex <- res_mal[res_mal$note == "exact" | grepl("^exact", res_mal$note), ]
gx <- rma.glmm(measure = "PLO", xi = residual_events, ni = n_completion, data = ex, method = "ML")
px <- predict(gx, transf = transf.ilogit)
add(data.frame(outcome = "Residual malignancy (proportion)", analysis = "GLMM, studies with exact counts only",
               k = gx$k, OR = px$pred, LCL = px$ci.lb, UCL = px$ci.ub, PI_low = px$pi.lb, PI_up = px$pi.ub,
               p = NA, I2 = gx$I2, tau2 = gx$tau2, Q = NA, Q_p = NA))

# Sensitivity: possible overlap of Benek 2015 with Gür 2019 (same department)
gb <- rma.glmm(measure = "PLO", xi = residual_events, ni = n_completion, data = res_mal[res_mal$study != "Benek 2015", ], method = "ML")
pb <- predict(gb, transf = transf.ilogit)
add(data.frame(outcome = "Residual malignancy (proportion)", analysis = "GLMM, excluding Benek 2015 (possible overlap with Gür 2019)",
               k = gb$k, OR = pb$pred, LCL = pb$ci.lb, UCL = pb$ci.ub, PI_low = pb$pi.lb, PI_up = pb$pi.ub,
               p = NA, I2 = gb$I2, tau2 = gb$tau2, Q = NA, Q_p = NA))

## 6. Export ----------------------------------------------------------------------
results <- do.call(rbind, res)
write.csv(results, file.path(out_dir, "results.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(do.call(rbind, loo), file.path(out_dir, "leave_one_out.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(do.call(rbind, absx), file.path(out_dir, "absolute_effects.csv"), row.names = FALSE, fileEncoding = "UTF-8")

## 7. Forest plots ------------------------------------------------------------------
forest_one <- function(o, file_stub, panel = NULL) {
  d <- dat[dat$outcome == o & dat$set == "Main", ]
  dz <- d$ev_ct == 0 & d$ev_tt == 0
  nz <- d$study[dz]                       # double-zero: not estimable, listed under the plot
  d  <- d[!dz, ]; d <- d[order(d$study), ]
  es <- escalc("OR", ai = ev_ct, n1i = n_ct, ci = ev_tt, n2i = n_tt, data = d,
               add = 0.5, to = "only0", slab = study)
  m  <- rma(yi, vi, data = es, method = "DL", test = "adhoc")
  k  <- nrow(d)
  draw <- function() {
    par(mar = c(5, 0, 1.5, 0), cex = 0.8, font = 1)
    forest(m, atransf = exp, at = log(c(0.01, 0.1, 0.5, 1, 2, 10, 100)), xlim = c(-18, 9),
           alim = log(c(0.01, 100)), ilab = cbind(paste0(d$ev_ct, "/", d$n_ct), paste0(d$ev_tt, "/", d$n_tt)),
           ilab.xpos = c(-9.6, -6.9), cex = 0.8, header = c("Study", "OR [95% CI]"), ylim = c(-2, k + 3),
           xlab = "Odds ratio (log scale)", addpred = TRUE, refline = 0, showweights = FALSE,
           mlab = bquote(paste("Random effects (DL, modified HK): ", I^2, " = ", .(sprintf("%.0f", m$I2)), "%, ",
                               tau^2, " = ", .(sprintf("%.2f", m$tau2)))),
           slab = sub("Eroglu", "Ero\u011flu", d$study))
    text(c(-9.6, -6.9), k + 2, c("Completion", "Total"), font = 2, cex = 0.8)
    text(c(-9.6, -6.9), k + 1.3, c("events/n", "events/n"), font = 3, cex = 0.7)
    text(c(-0.25, 0.25), k + 1.3, c("Favours completion", "Favours total"), pos = c(2, 4), font = 3, cex = 0.7)
    if (!is.null(panel)) mtext(panel, side = 3, adj = 0, line = 0.2, font = 2)
    if (length(nz)) mtext(paste("Not estimable (no events in either group):", paste(nz, collapse = ", ")),
                          side = 1, adj = 0, line = 3.9, cex = 0.65, font = 3)
  }
  h <- 1.9 + 0.24 * (k + 4)
  pdf(file.path(out_dir, paste0(file_stub, ".pdf")), width = 8.3, height = h); draw(); dev.off()
  png(file.path(out_dir, paste0(file_stub, ".png")), width = 8.3, height = h, units = "in", res = 600); draw(); dev.off()
}
forest_one("Transient_hypopara", "Figure2A_transient_hypoparathyroidism", "A  Transient hypoparathyroidism")
forest_one("Permanent_hypopara", "Figure2B_permanent_hypoparathyroidism", "B  Permanent hypoparathyroidism")
forest_one("Transient_RLN",      "Figure3A_transient_RLN_palsy",          "A  Transient RLN palsy")
forest_one("Permanent_RLN",      "Figure3B_permanent_RLN_palsy",          "B  Permanent RLN palsy")
forest_one("Haematoma",          "FigureS2A_haematoma",                   "A  Haematoma or reoperation for bleeding")
forest_one("Wound_infection",    "FigureS2B_wound_infection",             "B  Wound infection")

# Residual malignancy
res_plot <- res_mal[order(as.numeric(sub(".* ([0-9]{4}).*", "\\1", res_mal$study)), res_mal$study), ]
res_plot$study <- sub("Kisaoglu", "K\u0131sao\u011flu", sub("Eroglu", "Ero\u011flu", res_plot$study))
draw_res <- function() {
  res_mal <- res_plot
  par(mar = c(4, 0, 1.5, 0), cex = 0.8)
  es <- escalc("PR", xi = residual_events, ni = n_completion, data = res_mal, slab = study)
  ci <- t(mapply(function(x, n) binom.test(x, n)$conf.int, res_mal$residual_events, res_mal$n_completion))
  forest(es$yi, ci.lb = ci[, 1], ci.ub = ci[, 2], slab = res_mal$study, xlim = c(-0.9, 1.45), alim = c(0, 1),
         at = seq(0, 1, 0.2), ylim = c(-2.5, nrow(res_mal) + 3),
         ilab = paste0(res_mal$residual_events, "/", res_mal$n_completion), ilab.xpos = -0.25,
         header = c("Study", "Proportion [95% CI]"), xlab = "Proportion with residual carcinoma", refline = NA)
  addpoly(pg$pred, ci.lb = pg$ci.lb, ci.ub = pg$ci.ub, rows = -1, mlab = "Random-intercept logistic model")
  segments(pg$pi.lb, -1.9, pg$pi.ub, -1.9, lwd = 1.5)
  text(-0.25, nrow(res_mal) + 2, "Events/n", font = 2, cex = 0.8)
  text(1.05, -1.9, "95% prediction interval", pos = 4, cex = 0.7, font = 3)
}
h4 <- 1.6 + 0.19 * (nrow(res_plot) + 5)
pdf(file.path(out_dir, "Figure4_residual_malignancy.pdf"), width = 8.3, height = h4); draw_res(); dev.off()
png(file.path(out_dir, "Figure4_residual_malignancy.png"), width = 8.3, height = h4, units = "in", res = 600); draw_res(); dev.off()

cat("\nDone. Results written to", normalizePath(out_dir), "\n")
sessionInfo()
