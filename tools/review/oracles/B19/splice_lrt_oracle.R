# Second check of TestDifferentialSplicingByLikelihoodRatio (TRANS-SPLICE-001) with lme4 (run only): without a threshold the model
# of Shen et al. 2014 is, per condition, a logistic mixed model with offset ln(l_I / l_S).
#   Rscript splice_lrt_oracle.R CASES OUT      (cases of splice_lrt_oracle.py; writes id, psi1, sd1, psi2, sd2)
suppressMessages(library(lme4))
args <- commandArgs(TRUE)
cases <- read.delim(args[1], header = FALSE, colClasses = "character")
control <- glmerControl(optimizer = "bobyqa", check.conv.singular = "ignore", optCtrl = list(rhoend = 1e-9))
numbers <- function(x) as.numeric(strsplit(x, ",")[[1]])
fit <- function(i, s, offset) {
  d <- data.frame(i, s, k = factor(seq_along(i)), o = offset)
  suppressWarnings(suppressMessages(
    glmer(cbind(i, s) ~ 1 + offset(o) + (1 | k), d, binomial, nAGQ = 60, control = control)))
}
out <- file(args[2], "w")
for (r in seq_len(nrow(cases))) {
  x <- cases[r, ]
  o <- log(as.numeric(x[[6]]) / as.numeric(x[[7]]))
  counts <- lapply(x[2:5], numbers)
  row <- tryCatch({
    a <- fit(counts[[1]], counts[[2]], o); b <- fit(counts[[3]], counts[[4]], o)
    c(plogis(fixef(a)), sqrt(VarCorr(a)$k[1]), plogis(fixef(b)), sqrt(VarCorr(b)$k[1]))
  }, error = function(e) rep(NA, 4))
  cat(x[[1]], format(unname(row), digits = 12), sep = "\t", file = out); cat("\n", file = out)
}
close(out)
