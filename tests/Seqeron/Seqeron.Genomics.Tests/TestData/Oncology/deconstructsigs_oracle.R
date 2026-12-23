# Oracle: real deconstructSigs 1.9.0 R sources (whichSignatures.R, internal.scripts.R, golden_section_search.R, normalize.data.R) + real .rda tables
# usage: Rscript deconstructsigs_oracle.R <checkout of raerose01/deconstructSigs v1.9.0> <work directory>
D <- commandArgs(TRUE)[1]; W <- commandArgs(TRUE)[2]
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))))
for (f in c("normalize.data.R","internal.scripts.R","golden_section_search.R","whichSignatures.R")) source(file.path(D,"R",f))
for (f in c("tri.counts.exome","tri.counts.genome","signatures.cosmic")) load(file.path(D,"data",paste0(f,".rda")))
v34 <- read.table(file.path(here, "..", "Cosmic", "COSMIC_v3.4_SBS_GRCh37.txt"), sep="\t", header=TRUE, row.names=1, check.names=FALSE)
sigs34 <- as.data.frame(t(as.matrix(v34)), check.names=FALSE)
chan <- colnames(signatures.cosmic)
sigs34 <- sigs34[, chan]
write.table(signatures.cosmic, file.path(W, "deconstructsigs_signatures_cosmic_v2.tsv"), sep="\t", quote=FALSE, col.names=NA)
fmt <- function(x) paste(sprintf("%.17g", as.numeric(x)), collapse=",")
out <- file(file.path(W, "deconstructsigs_whichsignatures_oracle.tsv"),"w")
writeLines("# set\tcase\tparams\tcounts\tweights\tunknown\ttumor", out)
set.seed(20260723)
run <- function(setname, sigdf, i, params, counts, ...) {
  tum <- as.data.frame(matrix(counts, nrow=1, dimnames=list("s", chan)), check.names=FALSE)
  r <- whichSignatures(tumor.ref=tum, sample.id="s", signatures.ref=sigdf, contexts.needed=TRUE, ...)
  writeLines(paste(setname, i, params, paste(counts, collapse=","), fmt(r$weights), sprintf("%.17g", r$unknown), fmt(r$tumor), sep="\t"), out)
}
mk <- function(sigm, k, total) {
  idx <- sample(nrow(sigm), k); e <- as.numeric(rmultinom(1, total, runif(k, 0.1, 1)))
  p <- colSums(sweep(as.matrix(sigm)[idx,,drop=FALSE], 1, e/sum(e), "*"))
  as.integer(rmultinom(1, total, p/sum(p)))
}
for (i in 1:25) {
  cnt <- mk(signatures.cosmic, sample(2:5,1), sample(c(150,500,2000,8000),1))
  run("v2", signatures.cosmic, i, "default", cnt)
  run("v2", signatures.cosmic, i, "cutoff=0.02", cnt, signature.cutoff=0.02)
  run("v2", signatures.cosmic, i, "cutoff=0.1", cnt, signature.cutoff=0.1)
  run("v2", signatures.cosmic, i, "tri=exome", cnt, tri.counts.method="exome")
  run("v2", signatures.cosmic, i, "tri=genome", cnt, tri.counts.method="genome")
  run("v2", signatures.cosmic, i, "tri=exome2genome", cnt, tri.counts.method="exome2genome")
  run("v2", signatures.cosmic, i, "tri=genome2exome", cnt, tri.counts.method="genome2exome")
  run("v2", signatures.cosmic, i, "limit=3", cnt, signatures.limit=3)
  as <- rownames(signatures.cosmic)[sort(sample(30, 9))]
  run("v2", signatures.cosmic, i, paste0("associated=", paste(match(as, rownames(signatures.cosmic)), collapse="|")), cnt, associated=as)
}
for (i in 1:8) {
  cnt <- mk(sigs34, sample(2:5,1), sample(c(500,3000),1))
  run("v34", sigs34, i, "default", cnt)
  run("v34", sigs34, i, "cutoff=0.03", cnt, signature.cutoff=0.03)
  run("v34", sigs34, i, "tri=exome", cnt, tri.counts.method="exome")
}
close(out)
