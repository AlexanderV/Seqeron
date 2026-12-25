# META-PATHWAY-001: runs the UNMODIFIED enrichit 0.2.8 (clusterProfiler's ORA engine, CRAN source tarball)
# ora_gson()/ora() on the cases written by pathway_enrichment_oracle.py. Only the S4 containers it needs
# (gson::GSON, enrichResult) are declared here. Usage:
#   Rscript pathway_enrichment_enrichit.R <unpacked enrichit dir> <cases.tsv> <out.tsv>
args <- commandArgs(trailingOnly = TRUE)
pkg <- args[1]
suppressMessages(library(Rcpp))
Sys.setenv(PKG_CPPFLAGS = paste0("-I", normalizePath(file.path(pkg, "src"))))
sourceCpp(file.path(pkg, "src", "enrichit.cpp"))
for (f in c("utilities.R", "ora.R", "ora_gson.R")) source(file.path(pkg, "R", f))
setClass("GSON", representation(gsid2gene = "data.frame", gsid2name = "ANY", species = "ANY", keytype = "ANY", gsname = "ANY"))
setClass("enrichResult", representation(result = "data.frame", pvalueCutoff = "numeric", pAdjustMethod = "character",
    qvalueCutoff = "numeric", gene = "character", universe = "character", geneSets = "list", organism = "ANY",
    keytype = "ANY", ontology = "ANY", readable = "logical"))
d <- read.delim(args[2], header = FALSE, colClasses = "character", col.names = c("case", "kind", "key", "value"))
out <- file(args[3], "w")
for (cs in split(d, factor(d$case, levels = unique(d$case)))) {
    opt <- function(k) cs$value[cs$kind == "opt" & cs$key == k]
    db <- cs[cs$kind == "db", ]
    gson <- new("GSON", gsid2gene = data.frame(gsid = db$key, gene = db$value), gsid2name = NULL,
                species = "x", keytype = "x", gsname = "x")
    universe <- cs$value[cs$kind == "bg"]
    options(enrichment_force_universe = opt("restrict") == "0")
    res <- suppressMessages(ora_gson(cs$value[cs$kind == "query"], pvalueCutoff = 1,
        universe = if (length(universe)) universe else NULL,
        minGSSize = as.numeric(opt("min")), maxGSSize = as.numeric(opt("max")), qvalueCutoff = 1, gson = gson))
    if (is.null(res)) next
    r <- res@result
    cat(sprintf("%s\t%s\t%d\t%d\t%d\t%d\t%.17g\t%.17g\n", cs$case[1], r$ID, r$Count, r$SetSize, r$DESize,
                r$UniverseSize, r$pvalue, r$p.adjust), sep = "", file = out)
}
close(out)
# Extreme-parameter tails: x, N, M, n -> phyper(x-1, M, N-M, n, lower.tail = FALSE)
for (t in list(c(20,8000,400,100), c(1,20000,1,1), c(60,20000,500,300), c(300,20000,500,500), c(5,20000,19990,10),
               c(900,20000,10000,1500), c(2,20000,3,2), c(150,20000,2000,200)))
    cat(sprintf("phyper x=%d N=%d M=%d n=%d %.17g\n", t[1], t[2], t[3], t[4], phyper(t[1]-1, t[3], t[2]-t[3], t[4], lower.tail = FALSE)))
