# Oracle for AnalyzeDifferentialAbundanceAldex2: the Bioconductor package ALDEx2 (aldex.clr, aldex.ttest,
# aldex.effect), run unmodified on random count tables.
#   Rscript aldex2_oracle.R [cases] [seed] [work_dir]
# 1. exact: the log-ratios, rab.* and expected p-values computed by the port from ALDEx2's own Dirichlet instances;
# 2. statistical: the port's own Monte-Carlo run against ALDEx2's (same mc), including effect sizes.
# Needs R with ALDEx2 and jsonlite, and dotnet.
suppressMessages({library(ALDEx2); library(jsonlite)})
args <- commandArgs(TRUE)
ncases <- if (length(args) > 0) as.integer(args[1]) else 60L
set.seed(if (length(args) > 1) as.integer(args[2]) else 1L)
work <- if (length(args) > 2) args[3] else tempfile("aldex2")
dir.create(work, showWarnings = FALSE, recursive = TRUE)
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
quiet <- function(e) { capture.output(r <- suppressWarnings(suppressMessages(e))); r }
denoms <- c(all = "All", iqlr = "InterQuartileLogRatio", zero = "Zero", lvha = "LowVarianceHighAbundance",
            median = "Median", user = "All")

cases <- list(); reference <- list()
i <- 0
while (length(cases) < ncases) {
  i <- i + 1
  gamma <- if (i %% 11 == 0) 0.5 else NULL
  statistical <- length(cases) < 12 || !is.null(gamma)
  mc <- if (statistical) 1000L else 16L
  denom <- names(denoms)[(i %% length(denoms)) + 1]
  paired <- i %% 7 == 0
  n1 <- sample(3:8, 1); n2 <- if (paired) n1 else sample(3:8, 1)
  if (i == 5 && !statistical) { n1 <- 55; n2 <- 52 }
  nf <- if (denom %in% c("iqlr", "lvha")) sample(150:250, 1) else sample(10:40, 1)
  base <- round(rexp(nf, 1 / 200))
  counts <- sapply(seq_len(n1 + n2), function(s) {
    mu <- base * ifelse(s > n1 & seq_len(nf) <= nf / 8, 4, 1)
    rnbinom(nf, mu = mu + 0.3, size = 3)
  })
  if (denom == "zero") counts[sample(nf, 2), seq_len(n1)] <- 0
  if (denom == "lvha") {  # ALDEx2 indexes features by sample numbers on zero-free tables, so keep some zeros
    counts[1, 1] <- 0
  }
  rownames(counts) <- sprintf("t%03d", seq_len(nf)); colnames(counts) <- sprintf("s%02d", seq_len(n1 + n2))
  if (denom == "lvha" && any(rowMeans(counts == 0) > 0.8)) next  # ALDEx2 deletes these and shifts its indices
  if (any(rowSums(counts) == 0)) next
  conds <- c(rep("A", n1), rep("B", n2))
  user <- if (denom == "user") sample(rownames(counts), 5) else character(0)
  denomArg <- if (denom == "user") match(user, rownames(counts)) else denom
  # every ninth case brings its own scale samples (samples x instances)
  scale <- if (i %% 9 == 0 && is.null(gamma)) matrix(rlnorm((n1 + n2) * mc, 0, 0.5), n1 + n2, mc) else NULL
  clr <- tryCatch(quiet(aldex.clr(as.data.frame(counts), conds, mc.samples = mc, denom = denomArg, gamma = if (is.null(scale)) gamma else scale)),
                  error = function(e) conditionMessage(e))
  if (is.character(clr)) {
    if (denom %in% c("iqlr", "lvha")) {  # the port must refuse the same selections
      cases[[length(cases) + 1]] <- list(taxa = rownames(counts), first = n1, counts = I(lapply(seq_len(n1 + n2), function(s) counts[, s])),
        denom = unname(denoms[denom]), paired = paired, mc = mc, gamma = NA, user = I(user))
      reference[[length(cases)]] <- list(error = clr)
    }
    next
  }
  tt <- quiet(aldex.ttest(clr, paired.test = paired))
  eff <- quiet(aldex.effect(clr, CI = TRUE, paired.test = paired))
  case <- list(taxa = rownames(counts), first = n1, counts = I(lapply(seq_len(n1 + n2), function(s) counts[, s])),
               denom = unname(denoms[denom]), paired = paired, mc = mc, gamma = if (is.null(gamma)) NA else gamma,
               user = I(user))
  if (!is.null(scale)) case$scale <- I(lapply(seq_len(n1 + n2), function(s) scale[s, ]))
  if (!statistical) {
    # For list denominators ("zero") ALDEx2 overwrites the Dirichlet instances with the log-ratios; 2^log-ratio is a
    # composition with the same log-ratios.
    instances <- getDirichletInstances(clr)
    if (denom == "zero" && is.null(gamma) && is.null(scale)) instances <- lapply(instances, function(m) 2^m)
    case$dirichlet <- I(lapply(unname(instances), function(m) I(lapply(seq_len(mc), function(k) unname(m[, k])))))
  }
  # A second, independent ALDEx2 run measures the Monte-Carlo spread of the reference itself.
  again <- if (statistical) quiet({
    other <- aldex.clr(as.data.frame(counts), conds, mc.samples = mc, denom = denomArg,
                       gamma = if (is.null(scale)) gamma else scale)
    list(tt = aldex.ttest(other, paired.test = paired), eff = aldex.effect(other, CI = TRUE, paired.test = paired))
  })
  cases[[length(cases) + 1]] <- case
  reference[[length(cases)]] <- list(again = again, tt = tt, eff = eff, statistical = statistical, analysis = getMonteCarloInstances(clr),
                                     denom = denom, paired = paired, gamma = !is.null(gamma))
}

write_json(cases, file.path(work, "cases.json"), digits = NA, auto_unbox = TRUE, na = "null")
driver <- readLines(file.path(here, "aldex2_driver.cs"))
writeLines(gsub("../../../../src", normalizePath(file.path(here, "../../../../src")), driver, fixed = TRUE),
           file.path(work, "aldex2_driver.cs"))
old <- setwd(work)
status <- system2("dotnet", c("run", "--no-cache", "-c", "Release", "aldex2_driver.cs", "--", "cases.json", "results.json"))
stopifnot(status == 0)
setwd(old)
cs <- fromJSON(file.path(work, "results.json"), simplifyVector = FALSE)

num <- function(rows, name) sapply(rows, function(r) as.numeric(r[[name]]))
exact <- c(logRatio = 0, rab = 0, welch = 0, welchBH = 0, wilcoxon = 0, wilcoxonBH = 0, paired = 0)
stat <- c(rab = 0, p = 0, diffBtw = 0, diffWin = 0, effect = 0, overlap = 0)
self <- stat
counts <- c(exactCases = 0, statisticalCases = 0, refused = 0, pairedCases = 0, gammaCases = 0, taxa = 0)
for (i in seq_along(cases)) {
  ref <- reference[[i]]; r <- cs[[i]]
  if (!is.null(ref$error) || !is.null(r$error)) {
    if (!is.null(ref$error) && !is.null(r$error)) counts["refused"] <- counts["refused"] + 1
    else cat("case", i, "error mismatch:", ref$error, r$error, "\n")
    next
  }
  tt <- ref$tt; eff <- ref$eff
  counts["taxa"] <- counts["taxa"] + nrow(tt)
  counts["pairedCases"] <- counts["pairedCases"] + ref$paired
  counts["gammaCases"] <- counts["gammaCases"] + ref$gamma
  p <- function(rows) cbind(num(rows, "WelchPValue"), num(rows, "WelchAdjustedPValue"),
                            num(rows, "WilcoxonPValue"), num(rows, "WilcoxonAdjustedPValue"))
  rp <- cbind(tt$we.ep, tt$we.eBH, tt$wi.ep, tt$wi.eBH)
  if (ref$statistical) {
    counts["statisticalCases"] <- counts["statisticalCases"] + 1
    rows <- r$full
    mine <- list(rab = num(rows, "MedianClr"), rabA = num(rows, "MedianClrCondition1"), rabB = num(rows, "MedianClrCondition2"),
                 p = p(rows), btw = num(rows, "DifferenceBetween"), win = num(rows, "DifferenceWithin"),
                 effect = num(rows, "Effect"), overlap = num(rows, "Overlap"))
    of <- function(x) list(rab = x$eff$rab.all, rabA = x$eff$rab.win.A, rabB = x$eff$rab.win.B,
                           p = cbind(x$tt$we.ep, x$tt$we.eBH, x$tt$wi.ep, x$tt$wi.eBH), btw = x$eff$diff.btw,
                           win = x$eff$diff.win, effect = x$eff$effect, overlap = x$eff$overlap)
    spread <- function(a, b) {
      within <- pmax(b$win, 1)
      c(rab = max(abs(a$rab - b$rab), abs(a$rabA - b$rabA), abs(a$rabB - b$rabB)), p = max(abs(a$p - b$p)),
        diffBtw = max(abs(a$btw - b$btw) / within), diffWin = max(abs(a$win - b$win) / within),
        effect = max(abs(a$effect - b$effect) / pmax(abs(b$effect), 1)), overlap = max(abs(a$overlap - b$overlap)))
    }
    stat <- pmax(stat, spread(mine, of(ref)))
    self <- pmax(self, spread(of(ref$again), of(ref)))
  } else if (!ref$gamma) {
    counts["exactCases"] <- counts["exactCases"] + 1
    rows <- r$fromInstances$rows
    mine <- r$fromInstances$logRatios   # [feature][sample][instance]
    for (s in seq_along(ref$analysis)) {
      m <- t(sapply(mine, function(f) unlist(f[[s]])))
      exact["logRatio"] <- max(exact["logRatio"], abs(m - ref$analysis[[s]]))
    }
    exact["rab"] <- max(exact["rab"], abs(num(rows, "MedianClr") - eff$rab.all),
                        abs(num(rows, "MedianClrCondition1") - eff$rab.win.A), abs(num(rows, "MedianClrCondition2") - eff$rab.win.B))
    d <- abs(p(rows) - rp)
    for (k in 1:4) exact[c("welch", "welchBH", "wilcoxon", "wilcoxonBH")[k]] <- max(exact[c("welch", "welchBH", "wilcoxon", "wilcoxonBH")[k]], d[, k])
    if (ref$paired) # deterministic in the paired design
      exact["paired"] <- max(exact["paired"], abs(num(rows, "DifferenceBetween") - eff$diff.btw),
                             abs(num(rows, "DifferenceWithin") - eff$diff.win), abs(num(rows, "Effect") - eff$effect),
                             abs(num(rows, "EffectLow") - eff$effect.low), abs(num(rows, "EffectHigh") - eff$effect.high),
                             abs(num(rows, "Overlap") - eff$overlap))
    if (max(d) > 1e-8) cat("case", i, ref$denom, "paired", ref$paired, "p diff", apply(d, 2, max), "\n")
  }
}
print(counts)
cat("exact (from ALDEx2's instances), max absolute difference:\n"); print(exact)
cat("independent Monte-Carlo runs (mc = 1000), max difference (diff.*, effect relative):\n")
print(rbind(port_vs_ALDEx2 = stat, ALDEx2_vs_ALDEx2 = self))

# 3. bias: 10 runs of each side on the first iqlr/zero, gamma and paired statistical cases; z of the difference of the
#    per-feature means (standard normal when the port samples the same distributions).
pick <- which(sapply(reference, function(r) isTRUE(r$statistical)))
pick <- unique(c(pick[1:2], Filter(function(i) reference[[i]]$gamma, pick)[1], Filter(function(i) reference[[i]]$paired, pick)[1]))
runs <- 10
replicated <- unlist(lapply(pick, function(i) lapply(seq_len(runs), function(s) c(cases[[i]], seed = 100L + s))), recursive = FALSE)
write_json(replicated, file.path(work, "bias.json"), digits = NA, auto_unbox = TRUE, na = "null")
old <- setwd(work)
stopifnot(system2("dotnet", c("run", "-c", "Release", "aldex2_driver.cs", "--", "bias.json", "bias_results.json")) == 0)
setwd(old)
b <- fromJSON(file.path(work, "bias_results.json"), simplifyVector = FALSE)
columns <- c(MedianClr = "rab.all", DifferenceBetween = "diff.btw", DifferenceWithin = "diff.win", Effect = "effect",
             WelchPValue = "we.ep", WilcoxonAdjustedPValue = "wi.eBH")
for (j in seq_along(pick)) {
  i <- pick[j]; k <- cases[[i]]
  counts <- sapply(k$counts, identity)
  rownames(counts) <- k$taxa; colnames(counts) <- sprintf("s%02d", seq_len(ncol(counts)))
  conds <- c(rep("A", k$first), rep("B", ncol(counts) - k$first))
  denom <- if (length(k$user)) match(k$user, k$taxa) else names(denoms)[match(k$denom, denoms)]
  refs <- lapply(seq_len(runs), function(s) quiet({
    x <- aldex.clr(as.data.frame(counts), conds, mc.samples = 1000, denom = denom, gamma = if (!is.null(k$scale)) do.call(rbind, k$scale) else if (is.na(k$gamma)) NULL else k$gamma)
    cbind(aldex.ttest(x, paired.test = k$paired), aldex.effect(x, paired.test = k$paired))
  }))
  for (name in names(columns)) {
    P <- sapply(seq_len(runs), function(s) num(b[[(j - 1) * runs + s]]$full, name))
    Q <- sapply(refs, function(r) r[[columns[[name]]]])
    se <- sqrt((apply(P, 1, var) + apply(Q, 1, var)) / runs)
    z <- ((rowMeans(P) - rowMeans(Q)) / se)[se > 0]
    cat(sprintf("bias case %d (%s, paired %s, gamma %s) %s: mean z %.2f, sd z %.2f, max |z| %.2f, max |mean difference| %.4f\n",
                i, k$denom, k$paired, !is.na(k$gamma), name, mean(z), sd(z), max(abs(z)), max(abs(rowMeans(P) - rowMeans(Q)))))
  }
}
