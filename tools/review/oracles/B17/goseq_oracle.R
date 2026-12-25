# Oracle for FitProbabilityWeightingFunction / FindPathwayEnrichmentLengthBiased: the Bioconductor package goseq
# (nullp + goseq, mgcv, BiasedUrn), run unmodified on random gene universes and compared with the C# port.
#   Rscript goseq_oracle.R [cases] [seed] [work_dir]
# Needs R with goseq and jsonlite (BiocManager::install("goseq")) and dotnet.
# Without an installed goseq, GOSEQ_SRC may name the R/ directory of the goseq 1.54.0 source package, whose files are
# then sourced unmodified (nullp, makespline, goseq).
suppressMessages({
  library(jsonlite); library(mgcv); library(BiasedUrn); library(BiocGenerics)
  if (nzchar(Sys.getenv("GOSEQ_SRC"))) {
    unfactor <- function(x) if (is.factor(x)) as.character(x) else x  # inputs here hold no factors
    for (f in c("nullp.R", "makespline.R", "goseq.R", "pp.R", "plotPWF.R", "reversemapping.R"))
      source(file.path(Sys.getenv("GOSEQ_SRC"), f))
  } else library(goseq)
})
args <- commandArgs(TRUE)
ncases <- if (length(args) > 0) as.integer(args[1]) else 200L
set.seed(if (length(args) > 1) as.integer(args[2]) else 1L)
work <- if (length(args) > 2) args[3] else tempfile("goseq")
dir.create(work, showWarnings = FALSE, recursive = TRUE)
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))

makecase <- function(i) {
  n <- sample(c(30:80, 100:600, 1000:3000), 1)
  len <- switch(sample(5, 1),
                round(rlnorm(n, 7, 1)),                         # typical transcript lengths
                sample(1:40, n, TRUE) * 100,                    # many ties
                round(runif(n, 100, 20000)),
                rlnorm(n, 0, 2),                                # non-integer bias values
                sample(c(3:12), n, TRUE))                       # few distinct values
  z <- as.numeric(scale(log(len)))
  p <- switch(sample(6, 1),
              plogis(-2 + 1.2 * z), plogis(-1.5 - 1.0 * z), rep(runif(1, 0.02, 0.6), n),
              plogis(-1 + 3 * sin(2 * z)), ifelse(z > 0, 0.7, 0.02), plogis(-3 + 0.3 * z^2))
  p[is.na(p)] <- 0.2
  de <- rbinom(n, 1, p)
  if (i %% 37 == 0) de[] <- 0
  if (i %% 41 == 0) de[] <- 1
  genes <- sprintf("g%04d", seq_len(n))
  if (i %% 3 == 0) len[sample(n, ceiling(n * runif(1, 0.01, 0.3)))] <- NA
  nsets <- sample(3:25, 1)
  sets <- lapply(seq_len(nsets), function(s) {
    size <- sample(c(1:10, 10:80, ceiling(n / 2)), 1)
    w <- if (runif(1) < 0.5) rep(1, n) else 1 + 4 * (de + (z > 0 & !is.na(z)))
    w[is.na(w)] <- 1
    sample(genes, min(size, n), prob = w)
  })
  names(sets) <- sprintf("s%02d", seq_len(nsets))
  list(genes = genes, lengths = len, de = genes[de == 1], sets = sets,
       repcnt = if (i <= 10) 20000L else 10L)
}

cases <- lapply(seq_len(ncases), makecase)
write_json(cases, file.path(work, "cases.json"), digits = NA, auto_unbox = FALSE, na = "null")
json <- readLines(file.path(work, "cases.json"))
json <- gsub('"repcnt":\\[([0-9]+)\\]', '"repcnt":\\1', json)
writeLines(json, file.path(work, "cases.json"))

file.copy(file.path(here, "goseq_driver.cs"), work, overwrite = TRUE)
driver <- readLines(file.path(work, "goseq_driver.cs"))
driver <- gsub("../../../../src", normalizePath(file.path(here, "../../../../src")), driver, fixed = TRUE)
writeLines(driver, file.path(work, "goseq_driver.cs"))
old <- setwd(work)
status <- system2("dotnet", c("run", "--no-cache", "-c", "Release", "goseq_driver.cs", "--", "cases.json", "results.json"))
stopifnot(status == 0)
setwd(old)
cs <- fromJSON(file.path(work, "results.json"), simplifyVector = FALSE)

# mgcv's pcls is not an exact solver here: for a decreasing trend goseq starts it at the knot positions (about 1e10) and
# cancellation costs up to ~1e-4 of the weight, and from other starts it can stop away from the optimum. "nullpExact" is
# the same goseq code with that one call replaced by quadprog::solve.QP (dual method) on the same matrices; the
# unmodified package is compared as well.
last <- new.env()
pclsExact <- function(G) {
  H <- crossprod(G$X) + G$sp * G$S[[1]]
  scale <- sqrt(rowSums(G$Ain^2))
  p <- quadprog::solve.QP(H, as.vector(crossprod(G$X, G$y)), t(G$Ain / scale), G$bin / scale)$solution
  # penalised sum of squares of the exact solution and of mgcv's pcls on the same problem
  objective <- function(b) sum((G$y - G$X %*% b)^2) + G$sp * as.numeric(crossprod(b, G$S[[1]] %*% b))
  last$exact <- objective(p)
  m <- suppressWarnings(mgcv::pcls(G))
  last$mgcv <- objective(m)
  p
}
nullpExact <- nullp
env <- new.env(parent = environment(nullp))
env$makespline <- get("makespline", environment(nullp))
env2 <- new.env(parent = environment(env$makespline))
env2$pcls <- pclsExact
environment(env$makespline) <- env2
environment(nullpExact) <- env

worst <- c(pwfUnmodified = 0, pUnmodified = 0, pwf = 0, wallenius = 0, walleniusAll = 0, hypergeometric = 0, adjusted = 0, samplingZ = 0)
differs <- c(increasing = 0, decreasing = 0)
# relative excess of the pcls objective over the exact one, over those cases (negative = pcls lower)
excess <- numeric(0)
counts <- c(compared = 0, rerrors = 0, bothErrors = 0, mismatch = 0, categories = 0, constant = 0)
for (i in seq_len(ncases)) {
  cc <- cases[[i]]; r <- cs[[i]]
  de <- as.integer(cc$genes %in% cc$de); names(de) <- cc$genes
  pwf <- tryCatch(suppressWarnings(nullpExact(de, bias.data = as.numeric(cc$lengths), plot.fit = FALSE)),
                  error = function(e) conditionMessage(e))
  if (is.character(pwf)) {
    counts["rerrors"] <- counts["rerrors"] + 1
    if (!is.null(r$error)) counts["bothErrors"] <- counts["bothErrors"] + 1
    else cat("case", i, "R error only:", pwf, "\n")
    next
  }
  if (!is.null(r$error)) { cat("case", i, "C# error only:", r$error, "\n"); counts["mismatch"] <- counts["mismatch"] + 1; next }
  if (all(de == 0) || all(de == 1)) {  # a constant response: goseq's own spline fit warns or fails here
    counts["constant"] <- counts["constant"] + 1
    cat("case", i, "constant response; goseq weight range", range(pwf$pwf, na.rm = TRUE), "\n")
    next
  }
  counts["compared"] <- counts["compared"] + 1
  original <- suppressWarnings(nullp(de, bias.data = as.numeric(cc$lengths), plot.fit = FALSE))
  mine <- sapply(r$pwf, function(v) if (is.null(v)) NA_real_ else v)
  stopifnot(identical(is.na(mine), is.na(pwf$pwf)))
  dp <- max(abs(mine - pwf$pwf) / pwf$pwf, na.rm = TRUE)
  if (dp > 1e-5) cat("case", i, "pwf rel diff", dp, "\n")
  worst["pwf"] <- max(worst["pwf"], dp)
  if (any(abs(mine - original$pwf) > 1e-3 * original$pwf, na.rm = TRUE)) {
    len <- as.numeric(cc$lengths); y <- de[!is.na(len)][order(len[!is.na(len)])]; size <- ceiling(length(y) / 10)
    trend <- if (sum(y[(length(y) - size):length(y)]) > sum(y[1:size])) "increasing" else "decreasing"
    differs[trend] <- differs[trend] + 1
    excess <- c(excess, last$mgcv / last$exact - 1)
  }
  worst["pwfUnmodified"] <- max(worst["pwfUnmodified"], abs(mine - original$pwf) / original$pwf, na.rm = TRUE)
  gene2cat <- cc$sets
  run <- function(method, all = FALSE, reps = 2000)
    { capture.output(res <- suppressMessages(goseq(pwf, gene2cat = gene2cat, method = method, use_genes_without_cat = all, repcnt = reps))); res }
  # goseq() takes a category -> genes list when more of the list values than names are genes, as here.
  for (kind in c("wallenius", "walleniusAll", "hypergeometric", "sampling")) {
    ref <- if (kind == "sampling") run("Sampling", reps = cc$repcnt)
           else run(if (kind == "hypergeometric") "Hypergeometric" else "Wallenius", kind == "walleniusAll")
    ours <- r[[kind]]
    stopifnot(setequal(ref$category, names(ours)))
    m <- t(sapply(ref$category, function(k) unlist(ours[[k]])))
    stopifnot(all(m[, 3] == ref$numDEInCat), all(m[, 4] == ref$numInCat))
    p <- cbind(ref$over_represented_pvalue, ref$under_represented_pvalue)
    if (kind == "sampling") {
      if (i <= 10) {  # two independent Monte Carlo runs: standardised difference of the two estimates
        q <- (p + m[, 1:2]) / 2
        z <- abs(p - m[, 1:2]) / sqrt(pmax(2 * q * (1 - q) / cc$repcnt, (2 / cc$repcnt)^2))
        worst["samplingZ"] <- max(worst["samplingZ"], z)
      }
    } else {
      counts["categories"] <- counts["categories"] + (kind == "wallenius") * nrow(m)
      d <- max(abs(m[, 1:2] - p))
      if (d > 1e-5) cat("case", i, kind, "p diff", d, "\n")
      worst[kind] <- max(worst[kind], d)
      if (kind == "wallenius") {
        capture.output(orig <- suppressMessages(goseq(original, gene2cat = gene2cat)))
        orig <- orig[match(ref$category, orig$category), ]
        worst["pUnmodified"] <- max(worst["pUnmodified"],
                                    abs(m[, 1:2] - cbind(orig$over_represented_pvalue, orig$under_represented_pvalue)))
      }
      if (kind == "wallenius")
        worst["adjusted"] <- max(worst["adjusted"], abs(m[, 5] - p.adjust(ref$over_represented_pvalue, "BH")))
    }
  }
}
print(counts)
cat("cases whose weights differ from the unmodified package by more than 0.1 %:\n")
print(differs)
cat("pcls objective relative to the exact one in those cases:", range(excess), "\n")
print(worst)
