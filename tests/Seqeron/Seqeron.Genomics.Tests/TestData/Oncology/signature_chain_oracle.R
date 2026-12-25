# R part of the chained signature oracle: the trinucleotide normalisation of deconstructSigs and the
# sum-constrained fit of sigminer, on the catalogs that SigProfilerMatrixGenerator produced.
#   R_LIBS=<library with nnls and quadprog> Rscript signature_chain_oracle.R <deconstructSigs> <sigminer> <in.tsv> <out.tsv>
# Unmodified: R/normalize.data.R of deconstructSigs (getTriContextFraction) with its tri.counts.{exome,genome}.rda,
# and R/sig_fit.R, R/sig_fit_refit.R, R/utils.R of sigminer. Replaced in sigminer, as in sigminer_fits_oracle.R:
# console output, cli, purrr::pmap, dplyr::bind_rows, the Rcpp function cosine (same formula) and round(), which
# returns its argument, so that the exposures keep all digits.
# in.tsv:  CASE <n> / CHAN <96 labels> / D <96 counts> / S <name> <96 weights>   (tab separated, values comma separated)
# out.tsv: NORM <n> <96 fractions>     exome2genome normalisation of the catalog
#          QP   <n> <K exposures>      sig_fit(method = "QP") of the catalog to the signatures
a <- commandArgs(TRUE)
source(file.path(a[1], "R", "normalize.data.R"))
for (f in c("tri.counts.exome", "tri.counts.genome")) load(file.path(a[1], "data", paste0(f, ".rda")))

env <- new.env()
for (f in c("send_elapsed_time", "send_success", "send_warning", "send_info")) assign(f, function(...) invisible(NULL), env)
env$send_stop <- function(...) stop(...)
env$round <- function(x, digits = 0) x
env$`%>%` <- function(l, r) eval(as.call(c(list(substitute(r)[[1]], l), as.list(substitute(r))[-1])), parent.frame())
env$cosine <- function(x, y) {
  if (is.vector(x)) return(sum(x * y) / (sqrt(sum(x * x)) * sqrt(sum(y * y))))
  outer(seq_len(ncol(x)), seq_len(ncol(y)), Vectorize(function(i, j) env$cosine(x[, i], y[, j])))
}
env$stub_cli_status <- function(...) 1
env$stub_cli_status_update <- env$stub_cli_status_clear <- function(...) NULL
env$stub_pmap <- function(l, f, ...) lapply(seq_along(l[[1]]), function(i) f(l[[1]][[i]], l[[2]], l[[3]][[i]], ...))
env$stub_bind_rows <- function(l) do.call(cbind, l)
rename <- function(e) {
  if (!is.call(e)) return(e)
  if (identical(e[[1]], as.name("::")) && as.character(e[[2]]) %in% c("cli", "purrr", "dplyr")) return(as.name(paste0("stub_", as.character(e[[3]]))))
  as.call(lapply(e, function(z) if (missing(z)) quote(expr = ) else rename(z)))
}
for (f in c("sig_fit.R", "sig_fit_refit.R", "utils.R")) for (e in parse(file.path(a[2], "R", f))) {
  if (is.call(e) && identical(as.character(e[[1]]), "<-") && (f != "utils.R" || identical(as.character(e[[2]]), "FrobeniusNorm"))) eval(rename(e), env)
}

j <- function(x) paste(ifelse(x == trunc(x) & abs(x) < 1e15, sprintf("%.0f", x), sprintf("%.17g", x)), collapse = ",")
v <- function(text) as.numeric(strsplit(text, ",")[[1]])
out <- file(a[4], "w")
case <- NA
channels <- NULL
signatures <- list()
counts <- NULL
finish <- function() {
  if (is.na(case)) return(invisible())
  tumor <- as.data.frame(matrix(counts, nrow = 1, dimnames = list("s", channels)), check.names = FALSE)
  writeLines(paste("NORM", case, j(as.numeric(getTriContextFraction(tumor, "exome2genome")[1, ])), sep = "\t"), out)
  S <- do.call(cbind, signatures)
  dimnames(S) <- list(channels, names(signatures))
  d <- matrix(counts, ncol = 1, dimnames = list(channels, "x"))
  writeLines(paste("QP", case, j(env$sig_fit(d, S, method = "QP")[, 1]), sep = "\t"), out)
}
for (line in readLines(a[3])) {
  parts <- strsplit(line, "\t")[[1]]
  if (parts[1] == "CASE") { finish(); case <- parts[2]; signatures <- list() }
  if (parts[1] == "CHAN") channels <- strsplit(parts[2], ",")[[1]]
  if (parts[1] == "D") counts <- v(parts[2])
  if (parts[1] == "S") signatures[[parts[2]]] <- v(parts[3])
}
finish()
close(out)
