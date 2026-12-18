# Diagnostic accuracy of CT signs. Counts are the cells both reviewers recorded.
# The target condition is gallbladder cancer. A sign that favours
# xanthogranulomatous cholecystitis is reversed before sensitivity and
# specificity are calculated. No continuity correction.

suppressPackageStartupMessages({
  library(lme4)
  library(metafor)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(file_arg)) normalizePath(sub("^--file=", "", file_arg)) else normalizePath("analysis/analysis.R")
repo_root <- normalizePath(file.path(dirname(script_path), ".."))
out_dir <- file.path(repo_root, "outputs")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

row <- function(study, year, xp, xt, gp, gt, flip) {
  data.frame(study = study, year = year, xp = xp, xt = xt, gp = gp, gt = gt,
             flip = flip, stringsAsFactors = FALSE)
}

# xp/xt = xanthogranulomatous cholecystitis with the printed sign / total
# gp/gt = gallbladder cancer with the printed sign / total
# flip = TRUE when the printed sign favours xanthogranulomatous cholecystitis

mucosa <- rbind(
  row("Goshima 2010", 2010, 12, 18, 3, 17, TRUE),
  row("Uchiyama 2009", 2009, 27, 32, 4, 21, TRUE),
  row("Chun 1997", 1997, 7, 11, 0, 17, TRUE),
  row("Chang 2010", 2010, 9, 25, 4, 56, TRUE),
  row("Zhang 2012", 2012, 8, 11, 3, 36, TRUE),
  row("Lee 2015", 2015, 18, 40, 6, 42, TRUE),
  row("Ito 2020", 2020, 6, 12, 23, 30, TRUE),
  row("Xiao 2022", 2022, 10, 20, 41, 43, FALSE),
  row("Bozer 2024", 2024, 43, 54, 1, 16, TRUE),
  row("Suzuki 2015", 2015, 3, 6, 2, 16, TRUE)
)

mucosa_extra <- rbind(
  row("Rajaguru 2018", 2018, 12, 22, 12, 101, TRUE),
  row("Agarwal 2013", 2013, 15, 31, 11, 167, TRUE),
  row("Jain 2012", 2012, 20, 22, 5, 15, TRUE)
)

nodule <- rbind(
  row("Goshima 2010", 2010, 11, 18, 5, 17, TRUE),
  row("Jain 2012", 2012, 17, 22, 6, 15, TRUE),
  row("Lee 2015", 2015, 11, 40, 0, 42, TRUE),
  row("Xiao 2022", 2022, 16, 20, 7, 43, TRUE),
  row("Chang 2010", 2010, 13, 25, 3, 56, TRUE),
  row("Bozer 2024", 2024, 32, 54, 3, 16, TRUE),
  row("Suzuki 2015", 2015, 3, 6, 1, 16, TRUE)
)

diffuse <- rbind(
  row("Chun 1997", 1997, 10, 11, 7, 17, TRUE),
  row("Uchiyama 2009", 2009, 16, 32, 7, 21, TRUE),
  row("Goshima 2010", 2010, 16, 18, 6, 17, TRUE),
  row("Chang 2010", 2010, 18, 25, 14, 56, TRUE),
  row("Zhang 2012", 2012, 4, 11, 2, 36, TRUE),
  row("Rajaguru 2018", 2018, 16, 22, 17, 101, TRUE),
  row("Ito 2020", 2020, 11, 13, 5, 33, TRUE),
  row("Bozer 2024", 2024, 38, 54, 2, 16, TRUE),
  row("Suzuki 2015", 2015, 3, 6, 3, 16, TRUE)
)

band <- rbind(
  row("Uchiyama 2009", 2009, 21, 32, 6, 21, TRUE),
  row("Zhang 2012", 2012, 9, 11, 5, 36, TRUE),
  row("Rajaguru 2018", 2018, 12, 22, 9, 101, TRUE),
  row("Ito 2020", 2020, 7, 13, 3, 33, TRUE),
  row("Huang 2024", 2024, 5, 22, 2, 13, TRUE)
)

mri_mucosa <- rbind(
  row("Kang 2013", 2013, 11, 14, 5, 19, TRUE),
  row("Lee 2015", 2015, 8, 19, 0, 15, TRUE),
  row("Han 2024", 2024, 7, 23, 7, 35, TRUE)
)

to_cancer <- function(d) {
  d$tp <- ifelse(d$flip, d$gt - d$gp, d$gp)
  d$fn <- ifelse(d$flip, d$gp, d$gt - d$gp)
  d$fp <- ifelse(d$flip, d$xt - d$xp, d$xp)
  d$tn <- ifelse(d$flip, d$xp, d$xt - d$xp)
  d$sens <- d$tp / (d$tp + d$fn)
  d$spec <- d$tn / (d$tn + d$fp)
  d
}

cp <- function(k, n) {
  if (n <= 0) return(c(NA, NA, NA))
  bt <- binom.test(k, n)
  c(bt$estimate, bt$conf.int[1], bt$conf.int[2])
}

study_rows <- function(d) {
  d <- to_cancer(d)
  out <- lapply(seq_len(nrow(d)), function(i) {
    s <- cp(d$tp[i], d$tp[i] + d$fn[i])
    p <- cp(d$tn[i], d$tn[i] + d$fp[i])
    data.frame(
      study = d$study[i], year = d$year[i],
      tp = d$tp[i], fn = d$fn[i], fp = d$fp[i], tn = d$tn[i],
      sens = s[1], sens_lo = s[2], sens_hi = s[3],
      spec = p[1], spec_lo = p[2], spec_hi = p[3],
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, out)
}

fit_bivariate <- function(d) {
  d <- to_cancer(d)
  long <- rbind(
    data.frame(study = d$study, type = "sens", e = d$tp, n = d$tp + d$fn),
    data.frame(study = d$study, type = "spec", e = d$tn, n = d$tn + d$fp)
  )
  long$type <- factor(long$type, levels = c("sens", "spec"))
  m <- glmer(
    cbind(e, n - e) ~ 0 + type + (0 + type | study),
    data = long, family = binomial,
    control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))
  )
  m
}

fit_uni <- function(k, n) {
  rma.glmm(xi = k, ni = n, measure = "PLO", method = "ML")
}

summ_prop <- function(fit, name) {
  b <- fixef(fit)[name]
  se <- sqrt(vcov(fit)[name, name])
  c(plogis(b), plogis(b - 1.96 * se), plogis(b + 1.96 * se))
}

ellipse_pts <- function(mu, sigma, n = 120) {
  r <- sqrt(qchisq(0.95, 2))
  ev <- eigen(sigma, symmetric = TRUE)
  if (any(ev$values < 0)) ev$values[ev$values < 0] <- 0
  rad <- ev$vectors %*% diag(sqrt(ev$values), 2)
  ang <- seq(0, 2 * pi, length.out = n)
  circle <- rbind(cos(ang), sin(ang))
  pts <- t(mu + r * rad %*% circle)
  data.frame(logit_sens = pts[, 1], logit_spec = pts[, 2],
             sens = plogis(pts[, 1]), fpr = 1 - plogis(pts[, 2]))
}

one <- function(name, label, d, model_pref) {
  d <- d[order(d$year, d$study), ]
  studies <- study_rows(d)
  studies$analysis <- name
  note <- "ok"
  model <- model_pref
  singular <- FALSE
  converged <- TRUE
  bi <- NULL
  if (model_pref == "bivariate" && nrow(d) >= 4) {
    bi <- tryCatch(fit_bivariate(d), error = function(e) e)
    if (inherits(bi, "error")) {
      note <- conditionMessage(bi)
      model <- "univariate"
      bi <- NULL
    } else if (!is.null(bi@optinfo$conv$lme4$messages)) {
      note <- paste(bi@optinfo$conv$lme4$messages, collapse = "; ")
    }
    if (!is.null(bi) && isSingular(bi, tol = 1e-4)) {
      singular <- TRUE
      note <- paste(note, "singular random-effects fit")
    }
  } else {
    model <- "univariate"
  }

  d2 <- to_cancer(d)
  sens_u <- tryCatch(fit_uni(d2$tp, d2$tp + d2$fn), error = function(e) e)
  spec_u <- tryCatch(fit_uni(d2$tn, d2$tn + d2$fp), error = function(e) e)
  uni_s <- if (inherits(sens_u, "error")) c(NA, NA, NA) else c(plogis(sens_u$beta), plogis(sens_u$ci.lb), plogis(sens_u$ci.ub))
  uni_p <- if (inherits(spec_u, "error")) c(NA, NA, NA) else c(plogis(spec_u$beta), plogis(spec_u$ci.lb), plogis(spec_u$ci.ub))

  if (!is.null(bi)) {
    ss <- summ_prop(bi, "typesens")
    pp <- summ_prop(bi, "typespec")
    vc <- as.matrix(vcov(bi))
    re <- as.matrix(VarCorr(bi)$study)
    # order sens, spec
    re <- re[c("typesens", "typespec"), c("typesens", "typespec")]
    colnames(re) <- rownames(re) <- c("sens", "spec")
    vc <- vc[c("typesens", "typespec"), c("typesens", "typespec")]
    conf <- ellipse_pts(fixef(bi)[c("typesens", "typespec")], vc)
    pred <- ellipse_pts(fixef(bi)[c("typesens", "typespec")], vc + re)
    # likelihood ratio draws from the mean
    draws <- MASS_mvrnorm(8000, fixef(bi)[c("typesens", "typespec")], vc)
    se <- plogis(draws[, 1]); sp <- plogis(draws[, 2])
    lrp <- se / (1 - sp); lrn <- (1 - se) / sp
    lr <- c(
      lrp = median(lrp), lrp_lo = unname(quantile(lrp, 0.025)), lrp_hi = unname(quantile(lrp, 0.975)),
      lrn = median(lrn), lrn_lo = unname(quantile(lrn, 0.025)), lrn_hi = unname(quantile(lrn, 0.975))
    )
    tau <- sqrt(diag(re))
    pred_sens <- plogis(fixef(bi)["typesens"] + c(-1, 1) * 1.96 * sqrt(vc[1, 1] + re[1, 1]))
    pred_spec <- plogis(fixef(bi)["typespec"] + c(-1, 1) * 1.96 * sqrt(vc[2, 2] + re[2, 2]))
  } else {
    if (inherits(sens_u, "error") || inherits(spec_u, "error")) {
      stop(name, " univariate failed")
    }
    ss <- c(plogis(sens_u$beta), plogis(sens_u$ci.lb), plogis(sens_u$ci.ub))
    pp <- c(plogis(spec_u$beta), plogis(spec_u$ci.lb), plogis(spec_u$ci.ub))
    conf <- NULL
    pred <- NULL
    lr <- c(lrp = NA, lrp_lo = NA, lrp_hi = NA, lrn = NA, lrn_lo = NA, lrn_hi = NA)
    tau <- c(sens = sens_u$tau, spec = spec_u$tau)
    pred_sens <- c(NA, NA)
    pred_spec <- c(NA, NA)
    vc <- matrix(NA, 2, 2)
    re <- matrix(NA, 2, 2)
  }

  prev <- median(d$gt / (d$xt + d$gt))
  deeks_p <- NA
  if (nrow(d) >= 10) {
    ess <- 4 * (d2$tp + d2$fn) * (d2$tn + d2$fp) / (d2$tp + d2$fn + d2$tn + d2$fp)
    # odds ratio from the cancer-positive table, 0.5 only inside the Deeks
    # regression when a cell is zero, and only for this regression
    a <- d2$tp; b <- d2$fp; c <- d2$fn; dd <- d2$tn
    a2 <- ifelse(a == 0, 0.5, a); b2 <- ifelse(b == 0, 0.5, b)
    c2 <- ifelse(c == 0, 0.5, c); d3 <- ifelse(dd == 0, 0.5, dd)
    dor <- (a2 / b2) / (c2 / d3)
    dk <- lm(log(dor) ~ I(1 / sqrt(ess)))
    deeks_p <- summary(dk)$coefficients[2, 4]
  }

  list(
    meta = list(
      name = name, label = label, model = model, k = nrow(d),
      note = note, singular = singular, converged = converged,
      sens = ss[1], sens_lo = ss[2], sens_hi = ss[3],
      spec = pp[1], spec_lo = pp[2], spec_hi = pp[3],
      tau_sens = unname(tau["sens"]), tau_spec = unname(tau["spec"]),
      pred_sens_lo = pred_sens[1], pred_sens_hi = pred_sens[2],
      pred_spec_lo = pred_spec[1], pred_spec_hi = pred_spec[2],
      rho = unname(re[1,2] / sqrt(re[1,1] * re[2,2])),
    lrp = unname(lr["lrp"]), lrp_lo = unname(lr["lrp_lo"]), lrp_hi = unname(lr["lrp_hi"]),
      lrn = unname(lr["lrn"]), lrn_lo = unname(lr["lrn_lo"]), lrn_hi = unname(lr["lrn_hi"]),
      prevalence = prev,
      n_xgc = sum(d$xt), n_gbc = sum(d$gt),
      deeks_p = deeks_p,
      uni_sens = uni_s[1], uni_sens_lo = uni_s[2], uni_sens_hi = uni_s[3],
      uni_spec = uni_p[1], uni_spec_lo = uni_p[2], uni_spec_hi = uni_p[3]
    ),
    studies = studies,
    conf = if (!is.null(conf)) transform(conf, analysis = name, region = "confidence") else NULL,
    pred = if (!is.null(pred)) transform(pred, analysis = name, region = "prediction") else NULL
  )
}

MASS_mvrnorm <- function(n, mu, sigma) {
  p <- length(mu)
  ev <- eigen(sigma, symmetric = TRUE)
  if (any(ev$values < -1e-8)) stop("covariance not positive")
  ev$values[ev$values < 0] <- 0
  y <- matrix(rnorm(n * p), n)
  y %*% diag(sqrt(ev$values), p) %*% t(ev$vectors) + rep(mu, each = n)
}

set.seed(566907)
pieces <- list(
  one("mucosa", "Disrupted or absent mucosal line", mucosa, "bivariate"),
  one("mucosa_no_suzuki", "mucosa no Suzuki", mucosa[mucosa$study != "Suzuki 2015", ], "bivariate"),
  one("mucosa_no_ito", "mucosa no Ito", mucosa[mucosa$study != "Ito 2020", ], "bivariate"),
  one("mucosa_no_suzuki_ito", "mucosa no Suzuki/Ito", mucosa[!mucosa$study %in% c("Suzuki 2015","Ito 2020"), ], "bivariate"),
  one("mucosa_highrisk", "mucosa high risk only", mucosa[!mucosa$study %in% c("Ito 2020","Xiao 2022"), ], "bivariate"),
  one("mucosa_broad", "Disrupted or absent mucosal line, broader definition", rbind(mucosa, mucosa_extra), "bivariate"),
  one("mucosa_broad_no_agarwal", "broad no Agarwal", rbind(mucosa, mucosa_extra[mucosa_extra$study != "Agarwal 2013", ]), "bivariate"),
  one("mucosa_broad_no_jain", "broad no Jain", rbind(mucosa, mucosa_extra[mucosa_extra$study != "Jain 2012", ]), "bivariate"),
  one("nodule", "Absent intramural nodule", nodule, "bivariate"),
  one("nodule_no_suzuki", "nodule no Suzuki", nodule[nodule$study != "Suzuki 2015", ], "bivariate"),
  one("nodule_no_jain", "Absent intramural nodule, without Jain 2012", nodule[nodule$study != "Jain 2012", ], "bivariate"),
  one("nodule_highrisk", "nodule high risk only", nodule[nodule$study != "Xiao 2022", ], "bivariate"),
  one("diffuse", "Absent diffuse wall thickening", diffuse, "bivariate"),
  one("diffuse_no_suzuki", "diffuse no Suzuki", diffuse[diffuse$study != "Suzuki 2015", ], "bivariate"),
  one("diffuse_no_ito", "diffuse no Ito", diffuse[diffuse$study != "Ito 2020", ], "bivariate"),
  one("diffuse_no_suzuki_ito", "diffuse no Suzuki/Ito", diffuse[!diffuse$study %in% c("Suzuki 2015","Ito 2020"), ], "bivariate"),
  one("diffuse_highrisk", "diffuse high risk only", diffuse[!diffuse$study %in% c("Ito 2020","Rajaguru 2018"), ], "bivariate"),
  one("band", "Absent intramural nodule or band", band, "bivariate"),
  one("band_no_ito", "band no Ito", band[band$study != "Ito 2020", ], "bivariate"),
  one("mri_mucosa", "Disrupted or absent mucosal line on MRI", mri_mucosa, "univariate")
)

meta <- lapply(pieces, `[[`, "meta")
studies <- do.call(rbind, lapply(pieces, `[[`, "studies"))
regions <- do.call(rbind, Filter(Negate(is.null), unlist(lapply(pieces, function(z) list(z$conf, z$pred)), recursive = FALSE)))

write.csv(studies, file.path(out_dir, "study_estimates.csv"), row.names = FALSE)
if (!is.null(regions)) write.csv(regions, file.path(out_dir, "sroc_regions.csv"), row.names = FALSE)
write_json(meta, file.path(out_dir, "summary.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)

for (m in meta) {
  cat(sprintf(
    "%s | %s k=%d sens %.3f (%.3f-%.3f) spec %.3f (%.3f-%.3f) tauS %.3f tauP %.3f prev %.3f deeks %s | %s\n",
    m$name, m$model, m$k, m$sens, m$sens_lo, m$sens_hi, m$spec, m$spec_lo, m$spec_hi,
    m$tau_sens, m$tau_spec, m$prevalence,
    ifelse(is.null(m$deeks_p) || is.na(m$deeks_p), "NA", sprintf("%.3f", m$deeks_p)),
    m$note
  ))
}
