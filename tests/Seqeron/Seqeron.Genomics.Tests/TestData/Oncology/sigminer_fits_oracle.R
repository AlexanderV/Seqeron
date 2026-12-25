# Runs sigminer's own sig_fit and sig_fit_bootstrap (methods QP, NNLS, likelihood, lrt; auto_reduce; rel_threshold).
#   R_LIBS=<library with nnls and quadprog> Rscript sigminer_fits_oracle.R <sigminer> <COSMIC_v3.4_SBS_GRCh37.txt> <out.txt> <first case> <number of cases> [<more cases> ...]
# Not changed (but see EXACT and LOOP): R/sig_fit.R, R/sig_fit_refit.R, R/sig_fit_bootstrap.R, FrobeniusNorm of R/utils.R. Replaced: console output,
# cli, purrr::pmap, dplyr::bind_rows (list of vectors -> matrix), the Rcpp function cosine (same formula), and round(), which
# returns its argument, so that the results keep all digits (sigminer rounds exposures to 6, errors to 3 decimals).
# Lines of a case (tab separated, vectors comma separated):
#   CASE  number  signatures: "C" + column numbers of the COSMIC file, or "R" + integer columns joined by ";" (divided by their sum)
#   D     catalog
#   FIT   method  auto_reduce  rel_threshold  ll_add  ll_keep  alpha  number of reduction steps  exposures ("stop": sigminer stops with an error)
#   EXACT the same fields after a FIT line "likelihood" whose result depends on rounding noise: the result when the costs of leaving
#         a signature out are rounded to 9 decimals. A signature without weight then costs 0 instead of about 1e-13 of either sign.
#   LOOP  method  gain  steps  exposures: auto_reduce with "cosine < 2" for "cosine < 0.95" and another gain than 0.01. With its own
#         limits the search of sigminer ends with its first step in all cases tried; this runs the other steps of the same code.
#   BOOT  method  auto_reduce  rel_threshold  resampled catalogs joined by ";"  exposures by replicate joined by ";"  errors  cosines ("NA": no fit)
#         (every fifth case; not with one signature, where sig_fit_bootstrap always stops)
a <- commandArgs(TRUE)
env <- new.env()
steps <- 0L
for (f in c("send_elapsed_time", "send_success", "send_warning")) assign(f, function(...) invisible(NULL), env)
env$send_info <- function(...) { if (startsWith(paste0(...), "Dropping reference")) steps <<- steps + 1L; invisible(NULL) }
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
changed <- function(lines, f) {
  if (f == "sig_fit_refit.R") {  # the costs of the backward sweep pass through exact(), which returns them unchanged except for EXACT lines
    stopifnot(sum(grepl("which.min(costs)", lines, fixed = TRUE)) == 1)
    return(sub("which.min(costs)", "which.min(exact(costs))", lines, fixed = TRUE))
  }
  # the two similarity limits of auto_reduce become variables, 0.95 and 0.01 except in LOOP lines
  if (f != "sig_fit.R") return(lines)
  stopifnot(sum(grepl("sim < 0.95", lines, fixed = TRUE)) == 3, sum(grepl("sim + 0.01", lines, fixed = TRUE)) == 3)
  gsub("sim < 0.95", "sim < sufficient", gsub("sim + 0.01", "sim + gain", lines, fixed = TRUE), fixed = TRUE)
}
for (f in c("sig_fit.R", "sig_fit_refit.R", "sig_fit_bootstrap.R", "utils.R")) for (e in parse(text = changed(readLines(file.path(a[1], "R", f)), f))) {
  if (is.call(e) && identical(as.character(e[[1]]), "<-") && (f != "utils.R" || identical(as.character(e[[2]]), "FrobeniusNorm"))) eval(rename(e), env)
}
env$exact <- identity
env$sufficient <- 0.95
env$gain <- 0.01
seen <- NULL
real <- env$sig_fit
env$sig_fit <- function(...) { l <- list(...); seen <<- cbind(seen, l$catalogue_matrix[, 1]); real(...) }
j <- function(x, sep = ",") paste(ifelse(x == trunc(x) & abs(x) < 1e15, sprintf("%.0f", x), sprintf("%.17g", x)), collapse = sep)
v <- function(text) as.numeric(strsplit(text, ",")[[1]])
jj <- function(m) paste(apply(m, 2, j), collapse = ";")
cosmic <- as.matrix(read.delim(a[2], row.names = 1, check.names = FALSE))
out <- file(a[3], "w")
# Constructed catalogs. 9001: "likelihood" adds two signatures again one after the other, and a further round changes the set.
# 9002 and 9003: signatures without weight, whose order of removal decides the result.
constructed <- list("9001" = c("0,23,0,11,4,35,2,0,0,24,11;0,0,0,7,26,2,32,3,6,0,30;20,0,0,9,0,0,16,6,15,0,20;0,0,0,32,34,0,0,0,0,36,16;0,25,0,35,6,31,11,0,36,0,0;4,23,0,0,0,22,0,36,0,1,4;1,9,24,12,30,17,12,0,37,0,38;32,18,0,0,35,0,10,31,0,0,27;35,15,0,18,0,0,31,3,0,0,0",
                               "10,16,1,28,28,12,18,17,4,41,29"),
                    "9002" = c("0,10,16,5,0,21;0,24,23,9,29,39;0,10,28,39,9,35;0,28,0,21,35,39;28,1,0,9,17,35", "1,7,10,7,5,8"),
                    "9003" = c("29,24,0,15,23;29,0,10,4,21;0,15,14,30,22;18,25,0,30,1", "118,5,48,33,57"))
for (case in c(seq(as.integer(a[4]), length.out = as.integer(a[5])), as.integer(a[-(1:5)]))) {
  set.seed(case)
  dense <- case %% 40 == 9  # more than 12 signatures that all pass the presence test: greedy branch of find_minimal_set
  if (dense || runif(1) < 0.4) {
    s <- if (dense) sample(13:20, 1) else sample(2:18, 1); pick <- sample(ncol(cosmic), s); S <- cosmic[, pick, drop = FALSE]; label <- paste0("C", paste(pick, collapse = ","))
  } else {
    s <- sample(1:9, 1); k <- sample(max(s + 1, 4):30, 1)
    S <- matrix(floor(rgamma(k * s, 0.4) * 200), k, s); S[cbind(sample(k, s), 1:s)] <- 400; label <- paste0("R", jj(S))
  }
  given <- constructed[[as.character(case)]]
  if (!is.null(given)) { S <- sapply(strsplit(strsplit(given[1], ";")[[1]], ","), as.numeric); s <- ncol(S); label <- paste0("R", jj(S)) }
  k <- nrow(S); dimnames(S) <- list(paste0("c", 1:k), paste0("s", 1:s))
  P <- apply(S, 2, function(x) x / sum(x))
  noise <- sample(c(0, 0, 1, 3), 1)
  expo <- rgamma(s, sample(c(0.3, 1), 1), 1 / sample(c(20, 200, 3000), 1)) * (runif(s) < 0.6)
  if (dense) expo <- 1e4 + rexp(s, 1e-4)
  d <- rpois(k, P %*% expo) + (runif(k) < 0.4) * rpois(k, noise * mean(P %*% expo) + 0.5)
  if (case %% 7 == 3) d <- round(d * runif(k, 0.5, 2), 2)
  if (sum(d) < 1) d[1] <- 3
  if (!is.null(given)) d <- as.numeric(strsplit(given[2], ",")[[1]])
  names(d) <- rownames(S)
  cat("CASE\t", case, "\t", label, "\nD\t", j(d), "\n", sep = "", file = out)
  fit <- function(m, auto = FALSE, rel = 0, add = 8, keep = 8, alpha = 0.01) {
    steps <<- 0L
    r <- tryCatch(j(real(matrix(d, ncol = 1, dimnames = list(names(d), "x")), S, method = m, auto_reduce = auto, rel_threshold = rel,
                         ll_add = add, ll_keep = keep, alpha = alpha)[, 1]), error = function(e) "stop")
    cat("FIT", m, as.integer(auto), rel, add, keep, alpha, steps, r, sep = "\t", file = out); cat("\n", file = out)
    if (m != "likelihood") return(invisible())
    env$exact <- function(costs) base::round(costs, 9)
    e <- j(real(matrix(d, ncol = 1, dimnames = list(names(d), "x")), S, method = m, rel_threshold = rel, ll_add = add, ll_keep = keep)[, 1])
    env$exact <- identity
    if (max(abs(v(e) - v(r))) > 1e-6 * sum(d)) { cat("EXACT", m, 0, rel, add, keep, alpha, 0, e, sep = "\t", file = out); cat("\n", file = out) }
  }
  rel <- sample(c(0.01, 0.05, 0.1, 0.2), 1)
  for (m in c("QP", "NNLS")) { fit(m, FALSE, rel); fit(m, TRUE); if (runif(1) < 0.3) fit(m, TRUE, rel) }
  fit("likelihood"); fit("likelihood", rel = rel, add = sample(c(0.5, 2, 5, 20), 1), keep = sample(c(0.5, 2, 5, 20), 1))
  fit("lrt"); fit("lrt", rel = rel, alpha = sample(c(0.2, 0.05, 0.001, 1e-6), 1))
  if (case %% 4 == 1) for (m in c("QP", "NNLS")) {
    env$sufficient <- 2; env$gain <- sample(c(-0.002, -0.02, -0.2), 1); steps <- 0L
    r <- tryCatch(j(real(matrix(d, ncol = 1, dimnames = list(names(d), "x")), S, method = m, auto_reduce = TRUE)[, 1]), error = function(e) "stop")
    cat("LOOP", m, env$gain, steps, r, sep = "\t", file = out); cat("\n", file = out)
    env$sufficient <- 0.95; env$gain <- 0.01
  }
  if (case %% 5 == 0 && s > 1) for (m in c("QP", "NNLS", "likelihood", "lrt")) {
    if (case %% 7 == 3) next
    seen <- NULL; auto <- m %in% c("QP", "NNLS")
    r <- tryCatch(suppressWarnings(env$sig_fit_bootstrap(d, S, n = 3L, method = m, auto_reduce = auto, rel_threshold = rel)), error = function(e) NULL)
    if (is.null(r)) next
    cat("BOOT", m, as.integer(auto), rel, jj(seen), jj(r$expo), j(r$errors), j(r$cosine), sep = "\t", file = out); cat("\n", file = out)
  }
}
close(out)
