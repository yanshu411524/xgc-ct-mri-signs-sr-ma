# Exploratory meta-regression for the mucosal-line studies (k = 10),
# as specified in the protocol for signs with at least 10 studies.
suppressPackageStartupMessages(library(metafor))

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(file_arg)) normalizePath(sub("^--file=", "", file_arg)) else normalizePath("analysis/meta_regression.R")
repo_root <- normalizePath(file.path(dirname(script_path), ".."))
out_dir <- file.path(repo_root, "outputs")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

d <- read.csv(file.path(repo_root, "data", "study_estimates.csv"), stringsAsFactors = FALSE)
x <- d[d$analysis == "mucosa", ]
x$consec <- as.numeric(x$study %in% c("Ito 2020", "Xiao 2022"))
x$east <- as.numeric(x$study %in% c("Chun 1997", "Uchiyama 2009", "Chang 2010", "Zhang 2012",
                                    "Lee 2015", "Suzuki 2015", "Ito 2020", "Xiao 2022"))

res <- list()
for (scope in c("sens", "spec")) {
  xi <- if (scope == "sens") x$tp else x$tn
  ni <- if (scope == "sens") x$tp + x$fn else x$tn + x$fp
  for (mod in c("consec", "east", "both")) {
    mods <- switch(mod, consec = ~consec, east = ~east, both = ~consec + east)
    fit <- tryCatch(rma.glmm(measure = "PLO", xi = xi, ni = ni, mods = mods, data = x, method = "ML"),
                    error = function(e) e)
    if (!inherits(fit, "error")) {
      cf <- coef(summary(fit))
      for (term in rownames(cf)) {
        res[[length(res) + 1]] <- data.frame(
          scope = scope, model = mod, term = term,
          estimate = cf[term, "estimate"], se = cf[term, "se"],
          p = cf[term, "pval"], ci_lb = cf[term, "ci.lb"], ci_ub = cf[term, "ci.ub"]
        )
      }
    }
  }
}
res <- do.call(rbind, res)
write.csv(res, file.path(out_dir, "meta_regression.csv"), row.names = FALSE)
print(res)
