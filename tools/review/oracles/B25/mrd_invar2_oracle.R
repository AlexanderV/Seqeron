# ONCO-MRD-001 oracle: runs the ORIGINAL INVAR2 R functions (nrlab-CRUK/INVAR2, branch main) on the unit-test inputs.
# Needs R packages dplyr stringr tidyr tibble assertthat stringi OptimalCutpoints.
# Input directory, file names prefixed with "main_", from https://raw.githubusercontent.com/nrlab-CRUK/INVAR2/main/R/:
#   shared/detectionFunctions.R shared/common.R 1_parse/onTargetErrorRatesAndFilter.R 1_parse/createOnTargetMutationsTable.R
#   3_outlier_suppression/outlierSuppression.R 4_detection/generalisedLikelihoodRatioTest.R 5_analysis/analysisCalculations.R
# Optional 2nd argument: density.R of R trunk (https://raw.githubusercontent.com/wch/r-source/trunk/src/library/stats/R/density.R);
# it replaces density.default of an R < 4.4 by the corrected kernel lattice. Reference run: R 4.3.3, OptimalCutpoints 1.1-5.
# usage: Rscript mrd_invar2_oracle.R <dir> [density.R]
suppressPackageStartupMessages({library(dplyr);library(stringr);library(tidyr);library(tibble);library(assertthat)})
a <- commandArgs(TRUE); d <- a[1]
defs <- function(f){ for (e in parse(file.path(d,f))) if (is.call(e) && identical(e[[1]], as.name("<-"))) eval(e, globalenv()) }
source(file.path(d,"main_detectionFunctions.R"))
for (f in c("main_common.R","main_generalisedLikelihoodRatioTest.R","main_outlierSuppression.R","main_analysisCalculations.R")) defs(f)
defs("main_onTargetErrorRatesAndFilter.R"); createLoci <- createLociErrorRateTable; defs("main_createOnTargetMutationsTable.R")
if (length(a) > 1) { env <- new.env(parent = asNamespace("stats")); sys.source(a[2], env); density <- env$density.default }  # R >= 4.4 kernel lattice
p <- function(n, ...) cat(sprintf("%-28s", n), sprintf("%.17g", unlist(list(...))), "\n")
mol <- function(M,R,AF,e) { i <- rep(seq_along(M), R); m <- unlist(Map(function(a,b) rep(c(TRUE,FALSE), c(a,b-a)), M, R)); list(M=m, R=rep(1,length(m)), AF=rep(AF,R), e=rep(e,R)) }
lr <- function(n,M,R,AF,e){ v <- mol(M,R,AF,e); r <- calc_likelihood_ratio(v$M,v$R,v$AF,v$e); p(n, r$LR.no_size, r$p_mle) }
uu <- function(m) list(rep(m,50),rep(1000,50),rep(.4,50),rep(.001,50))
for (m in c(1,5,9,21)) do.call(lr, c(list(paste0("GLRT_uniform_",m)), uu(m)))
lr("GLRT_zeroBg_dp50000", rep(10,50),rep(1000,50),rep(.4,50),rep(1/50000,50))
lr("GLRT_zeroBg_dp2e6", rep(10,50),rep(1000,50),rep(.4,50),rep(1/2e6,50))
G <- function(af,e) af*(1-e)+(1-af)*e; mr <- function(af) round((.008*G(af,.002)+.002*(1-.008))*2000)
mm <- c(rep(mr(.5),20),rep(mr(.05),20)); lr("GLRT_weighted",mm,rep(2000,40),rep(c(.5,.05),each=20),rep(.002,40)); lr("GLRT_flat",mm,rep(2000,40),rep(.275,40),rep(.002,40))
lr("GLRT_mixedDepth", c(3,0,12), c(150,900,2500), c(.6,.2,.35), c(.0004,.002,.001))
# size: 10+2 mutant, 38+150 wt
M <- rep(c(TRUE,TRUE,FALSE,FALSE), c(10,2,38,150)); L <- rep(c(120,170,120,170), c(10,2,38,150))
pr <- function(t,M,L,P0,P1,e=.002,af=.4){ r <- calc_likelihood_ratio_with_RL(M,rep(1,length(M)),rep(af,length(M)),rep(e,length(M)),L,P0,P1); p(t,r$LR,r$p_mle) }
p0 <- ifelse(L==120,.2,.8); p1 <- ifelse(L==120,.8,.2)
pr("RL_discrete",M,L,p0,p1); un <- 1/241; pr("RL_discrete_onlyMut",M,L,ifelse(M,p0,un),ifelse(M,p1,un))
# EM not converged -> grid search
for (cs in list(c(.001,.4),c(.0011,.02),c(.00098,.002))) { Mg <- rep(c(TRUE,FALSE),c(1,999)); e <- cs[1]; af <- cs[2]; f <- rep(.004,1000); o <- rep(1,1000)
  p(paste("RL_grid_EM",e,af), calc_log_likelihood_with_RL(Mg,o,af,e,0,f,f,estimate_p_EM_with_RL(Mg,o,af,e,0,f,f))-calc_log_likelihood_with_RL(Mg,o,af,e,0,f,f,0), estimate_p_EM_with_RL(Mg,o,af,e,0,f,f)); pr(paste("RL_grid",e,af),Mg,0,f,f,e,af) }
P1g <- ifelse(Mg,.0045,.0040006); pr("RL_grid_size",Mg,0,rep(.004,1000),P1g,.002,.005)
# KDE
kde <- function(n,len,cnt,adj,lo,hi,at){ r <- estimate_real_length_probability(len,cnt,adj,lo,hi); p(n, r$probability[match(at,r$fragment_length)], sum(r$probability)) }
at <- c(60,118,120,121,122,150,170,180,300)
kde("KDE_a", c(120,121,180), c(60,40,50), .3, 60,300, at); kde("KDE_a_wide", c(120,121,180), c(60,40,50), 1.5, 60,300, at)
mL <- 90:200; mC <- round(1000*(dnorm(mL,145,14))+20*dnorm(mL,100,5)*10); nC <- round(8000*dnorm(mL,167,11)+900*dnorm(mL,145,14))
for (ad in c(.03,.25)) { kde(paste0("KDE_mut_",ad), mL,mC,ad,60,300,at); kde(paste0("KDE_nor_",ad), mL,nC,ad,60,300,at) }
b <- bw.nrd0(c(100,200)); kde("KDE_K1_h.5", c(100,200), c(1,1), .5/b, 99,101, 99:101)
kde("KDE_outside", c(40,100,120), c(50,30,20), .25, 60,300, at)
kde("KDE_single", 120, 100, .03, 60,300, at)
st <- bind_rows(tibble(MUTANT=TRUE,SIZE=mL,COUNT=mC), tibble(MUTANT=FALSE,SIZE=mL,COUNT=nC)) %>% group_by(MUTANT) %>% mutate(TOTAL=sum(COUNT),PROPORTION=COUNT/TOTAL) %>% ungroup()
mt <- tibble(MUTANT=M,SIZE=L,TUMOUR_AF=.4,BACKGROUND_AF=.002,P_ESTIMATE=0)
for (ow in c(FALSE,TRUE)) for (sm in c(.03,.25)) { r <- calculateLikelihoodRatioForSampleWithSize(mt,st,60,300,sm,ow); p(paste("SIZE",ow,sm),r$LR,r$P_MLE)
  r <- calculateLikelihoodRatioForSampleWithSize(mt,leaveOneOutFilter(mt,st),60,300,sm,ow); p(paste("SIZE_LOO",ow,sm),r$LR,r$P_MLE) }
# IMAFv2 by context
im <- tibble(MUTATION_CLASS=c("C/T","C/T","T/G"),TRINUCLEOTIDE=c("ACG","ACG","ATA"),A=c(0,6,3),DP=c(1000,2000,500),BACKGROUND_AF=c(.001,.001,.002)) %>% mutate(POS=1:3,AF=A/DP,ALT_F=A,ALT_R=0,REF_F=DP-A,REF_R=0,MUTATED_READS_PER_LOCI=A,LOCUS_NOISE.PASS=TRUE,BOTH_STRANDS.PASS=TRUE,OUTLIER.PASS=TRUE,SIZE=1,MUTANT=TRUE)
p("IMAFv2_ctx", calculateIMAFv2(im,FALSE)); im$OUTLIER.PASS[2] <- FALSE; p("IMAFv2_ctx_outlier", calculateIMAFv2(im,FALSE))
# repolish: molecule rows
rp <- function(n,A,D,taf,e,dpb=0,a=.05,at=.01,mx=10,noise=TRUE){ k <- length(A); t <- tibble(UNIQUE_POS=as.character(1:k),MUTATED_READS_PER_LOCI=A,DP=D,AF=A/D,TUMOUR_AF=taf,BACKGROUND_AF=e,BACKGROUND_DP=dpb,LOCUS_NOISE.PASS=noise,BOTH_STRANDS.PASS=TRUE)
  rows <- t[rep(1:k,D),]; rows$MUTANT <- unlist(Map(function(x,y) rep(c(TRUE,FALSE),c(x,y-x)),A,D))
  r <- repolish(rows,a,at,mx) %>% distinct(UNIQUE_POS,P_ESTIMATE,OUTLIER.PASS,MUTATED_READS_PER_LOCI,DP); r <- r[match(1:k,as.integer(r$UNIQUE_POS)),]
  tail <- mapply(function(x,y,q) if (x<=0) 1 else binom.test(x,y,q,alternative="greater")$p.value, r$MUTATED_READS_PER_LOCI,r$DP,r$P_ESTIMATE); p(n,r$P_ESTIMATE[1],r$OUTLIER.PASS,tail) }
rp("RP_planted",c(rep(1,9),50),rep(1000,10),rep(.4,10),rep(.001,10))
rp("RP_unevenDepth",c(4,0,1,3),c(4000,100,2000,300),c(.1,.9,.5,.4),rep(.0005,4))
rp("RP_bonferroni",c(1,0,0,6,30,30,30),c(1000,1000,1000,1000,1000,1000,1000),rep(.4,7),rep(.0002,7))
rp("RP_noMutant",c(0,0,1),c(1000,1000,50),rep(.4,3),rep(.001,3))
rp("RP_zeroBg",c(1,2,0),rep(1000,3),rep(.4,3),c(0,.0005,0),dpb=20000)
rp("RP_emStrong",c(2,1,9,9,0),c(1000,1000,1000,1000,1000),c(.05,.05,.05,.05,.05),rep(.0002,5))
rp("RP_bonf2",c(rep(1,4),rep(20,16),4),rep(1000,21),rep(.4,21),rep(.001,21))
rp("RP_allHigh",c(30,0),c(1000,0+1),rep(.4,2),rep(.001,2),at=.0000001,noise=c(TRUE,FALSE))
# loci error rate: duplicated sample ids, no coverage
le <- function(n,id,f,r,dp){ t <- tibble(PATIENT_SPECIFIC=FALSE,CASE_OR_CONTROL="case",SAMPLE_ID=id,ALT_F=f,ALT_R=r,DP=dp,UNIQUE_POS="1:5",MUTATION_CLASS="C/T",TRINUCLEOTIDE="ACG",PATIENT_MUTATION_BELONGS_TO="P",COSMIC=FALSE); r <- createLoci(t,.1,.01,FALSE); p(n,r$BACKGROUND_AF,r$N_SAMPLES,r$N_SAMPLES_WITH_SIGNAL,r$LOCUS_NOISE.PASS,r$DP_SUM) }
le("LOCI_dupIds",c(rep("A",20),paste0("B",1:9)),c(1,1,rep(0,27)),0,1000); le("LOCI_noCov",c("A","B"),0,0,0)
# trinucleotide background
bg <- tribble(~REF,~ALT,~TRINUCLEOTIDE,~F,~R,~DP,~LN, "C",".","ACG",0,0,10000,TRUE,"C","T","ACG",3,2,5000,TRUE,"C","T","ACG",4,0,1000,TRUE,"G","A","CGT",1,1,3000,TRUE,"G",".","CGT",0,0,7000,TRUE,"C","A","ACG",2,2,800,FALSE,"T",".","ATA",0,0,900,TRUE,"T","G","ATA",1,2,100,TRUE,"A","C","TAT",5,0,50,TRUE,"A",".","TAT",0,0,450,TRUE)
g <- function(t) t %>% mutate(SAMPLE_ID="S") %>% group_by(SAMPLE_ID,REF,ALT,TRINUCLEOTIDE) %>% summarize(MUTATED_READS_PER_LOCI=sum(F)+sum(R),DP_SUM=sum(DP),BACKGROUND_AF=(sum(F)+sum(R))/sum(DP),.groups='drop')
bs <- bg$F>0&bg$R>0|bg$F+bg$R==0
l <- list(PREFILTER=g(bg),LOCUS_NOISE=g(bg[bg$LN,]),BOTH_STRANDS=g(bg[bs,]),LOCUS_NOISE.BOTH_STRANDS=g(bg[bg$LN&bs,])); for (v in names(l)) l[[v]]$ERROR_RATE_TYPE <- str_to_lower(v)
print(as.data.frame(calculateBackgroundError(l,tibble(SAMPLE_ID="S",CASE_OR_CONTROL="case")) %>% errorTableComplementaryClasses() %>% filter(ERROR_RATE_TYPE=="locus_noise.both_strands")),digits=17)
# cut point
cp <- function(n,s,sd,c,cd){ mk <- function(x,dp,own) tibble(SAMPLE_ID=paste0(own,seq_along(x)),PATIENT="A",PATIENT_MUTATION_BELONGS_TO=ifelse(own,"A","B"),ADJUSTED_INVAR_SCORE.WITH_SIZE=x,DP=dp); r <- cutPointGLRT(mk(s,sd,TRUE),mk(c,cd,FALSE),TRUE); p(n,r$INVAR_SCORE_THRESHOLD,r$MAXIMUM_SPECIFICITY,r$SIZE_CUT_OFF) }
c1 <- c(0,0,.001,.0002,0,.003,.0005,0,.0009,.004); cp("CUT_1",c(.002,.01,.0004,.03,.0008),50000,c1,60000)
cp("CUT_depth",c(.002,.01,.0004,.03,.0008),c(5e4,7e4,9e4,5e4,6e4),c1,c(4e4,6e4,6e4,6e4,4e4,6e4,6e4,6e4,6e4,4e4)); cp("CUT_zero",c(.002,.01),50000,rep(0,5),60000)
rp("RP_weightDepth",c(5,1,2),c(2000,300,4000),c(.9,.1,.5),rep(.002,3))
rp("RP_threshold",c(1,1,1,3),c(1000,1000,1000,500),rep(.4,4),rep(.001,4),at=.005)
rp("RP_failFlag",c(1,1,9),rep(1000,3),rep(.4,3),rep(.001,3),noise=c(TRUE,TRUE,FALSE))
lr("GLRT_oneReadPerRow_e0", c(1,0), c(1,1), c(.4,.4), c(.5,.5))
for (ad in c(.03,.25)) { q <- suppressWarnings(density(mL, weights=mC/sum(mC), adjust=ad, from=59.5, to=300.5)); p(paste("DENS_mut",ad), q$bw, q$y[c(1,60,100,180,200,260,512)]) }
q <- suppressWarnings(density(c(40,100,120), weights=c(.5,.3,.2), bw=6, from=59.5, to=300.5)); p("DENS_out", q$bw, q$y[c(1,60,87,130,512)], q$x[c(1,60,512)])
