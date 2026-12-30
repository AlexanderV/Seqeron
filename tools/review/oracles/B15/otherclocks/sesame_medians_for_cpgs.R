# R5-A7: Sesame blood medians (sesameData v1.17.1 HM450 / EPIC .imputationDefault, Blood$median rounded to 3 decimals)
# for a list of CpGs. Usage: Rscript sesame_medians_for_cpgs.R <rda> <cpg-list.txt> <out.csv>
a <- commandArgs(TRUE)
e <- new.env(); load(a[1], e)
b <- e[[ls(e)[1]]]$Blood
cp <- readLines(a[2]); cp <- cp[nzchar(cp)]
m <- match(cp, b$Probe_ID)
ok <- !is.na(m)
cat("requested", length(cp), "found", sum(ok), "\n")
out <- data.frame(Probe_ID = cp[ok], median = formatC(round(b$median[m[ok]], 3), format = "f", digits = 3))
write.table(out, a[3], sep = ",", row.names = FALSE, quote = FALSE)
