# Reference values locked by MetagenomicsAnalyzer_Compositional_Tests (ALDEx2 1.34.0, scikit-bio for the transforms).
#   Rscript aldex2_fixtures.R
suppressMessages(library(ALDEx2))
quiet <- function(e) { capture.output(r <- suppressWarnings(suppressMessages(e))); r }
# Deterministic table: feature f (1..120), sample s (1..8; 1-4 condition A). Features 1-15 are 6x up in B.
counts <- sapply(1:8, function(s) sapply(1:120, function(f) {
  v <- (10 + (f * 37) %% 400) * (1 + ((f * s * 13 + s * 7) %% 11) / 20 * (1 + f %% 3))
  if (s > 4 && f <= 15) v <- v * 6
  if ((f * 7 + s) %% 29 == 0) v <- 0
  if (f > 100 && f <= 112) v <- 2000 + 10 * f + (f * s) %% 7   # invariant, abundant
  floor(v)
}))
rownames(counts) <- paste0("f", 1:120); colnames(counts) <- paste0("s", 1:8)
conds <- rep(c("A", "B"), each = 4)
for (d in c("iqlr", "lvha")) {
  set <- quiet(aldex.set.mode(as.data.frame(counts), conds, d))
  cat(d, "denominator features:", paste(set, collapse = ","), "\n")
}
show <- c(1, 3, 20, 58, 101)
for (paired in c(FALSE, TRUE)) {
  set.seed(1)
  x <- quiet(aldex.clr(as.data.frame(counts), conds, mc.samples = 4096, denom = "all"))
  r <- cbind(quiet(aldex.ttest(x, paired.test = paired)), quiet(aldex.effect(x, CI = TRUE, paired.test = paired)))
  cat("paired", paired, "\n")
  print(signif(r[show, c("rab.all", "diff.btw", "diff.win", "effect", "effect.low", "effect.high", "overlap",
                         "we.ep", "we.eBH", "wi.ep", "wi.eBH")], 5))
}
