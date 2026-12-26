# R side of multiple_testing_oracle.py: runs the UNMODIFIED StoreyLab/qvalue 2.15.0 R/pi0est.R and R/qvalue.R,
# stats::p.adjust and stats::t.test.  Usage: Rscript multiple_testing_oracle.R <dir with the two .R files> in.json out.json
suppressMessages(library(jsonlite))
args <- commandArgs(trailingOnly = TRUE)
source(file.path(args[1], "pi0est.R")); source(file.path(args[1], "qvalue.R"))
d <- fromJSON(args[2], simplifyVector = FALSE)
try_ <- function(e) tryCatch(suppressWarnings(e), error = function(err) NA)
pv <- lapply(d$pvalues, function(p) { p <- unlist(p)
    list(lambda = try_(pi0est(p, lambda = 0.05)$pi0), lambda5 = try_(pi0est(p, lambda = 0.5)$pi0),
         boot = try_(pi0est(p, pi0.method = "bootstrap")$pi0),
         smooth = try_(pi0est(p)$pi0), q = try_(qvalue(p, lfdr.out = FALSE)$qvalues)) })
welch <- lapply(d$tests, function(c) try_(t.test(unlist(c$x), unlist(c$y),
    alternative = c(TwoSided = "two.sided", Less = "less", Greater = "greater")[[c$alternative]])$p.value))
adj <- lapply(d$adjust, function(c) { p <- unlist(c$p)
    method <- c(Bonferroni = "bonferroni", Holm = "holm", BenjaminiHochberg = "BH")[[c$adjust]]
    q <- if (all(p == 1)) p else if (all(p == 0)) p else try_(switch(c$pi0,
        FixedLambda = qvalue(p, lambda = 0.05, lfdr.out = FALSE)$qvalues,
        Smoother = qvalue(p, lfdr.out = FALSE)$qvalues,
        Bootstrap = qvalue(p, pi0.method = "bootstrap", lfdr.out = FALSE)$qvalues))
    list(padj = as.list(p.adjust(p, method)), q = as.list(q)) })
write(toJSON(list(pvalues = pv, welch = welch, adjust = adj), auto_unbox = TRUE, digits = I(17), na = "null"), args[3])
