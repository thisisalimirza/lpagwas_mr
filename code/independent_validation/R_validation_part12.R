
# Independent validation of the custom MR code with established R packages.
# Packages: MendelianRandomization 0.10.0, TwoSampleMR, ieugwasr (PLINK clumping wrapper), MRPRESSO.
.libPaths(c("~/Rlib", .libPaths()))
suppressPackageStartupMessages({library(MendelianRandomization); library(TwoSampleMR); library(ieugwasr); library(MRPRESSO); library(dplyr)})
B <- "/workspace/lpa-horizon/v4build/"; A <- paste0(B,"analysis/"); D <- paste0(B,"data/"); V <- paste0(B,"valid/"); VW <- paste0(B,"v3work/locked/")
PLINK <- "/usr/bin/plink1.9"; LDREF <- paste0(D,"ld/ldref")
RES <- list(); add <- function(set, outcome, estimator, package, beta, se, k, extra=NA_real_, note="") RES[[length(RES)+1]] <<- data.frame(set=set, outcome=outcome, estimator=estimator, package=package, beta=beta, se=se, k=k, extra=extra, note=note, stringsAsFactors=FALSE)
mrp <- function(bx,sx,by,sy) MendelianRandomization::mr_input(bx=bx,bxse=sx,by=by,byse=sy)
# ---------- Part 1: estimator validation on the custom instrument sets ----------
est_sets <- function(f, set, outcome, with_egger_wm=TRUE) {
  d <- read.delim(f, check.names=FALSE); k <- nrow(d); o <- mrp(d$bx,d$sx,d$by,d$sy)
  r <- MendelianRandomization::mr_ivw(o, model="random"); add(set,outcome,"IVW (random effects)","MendelianRandomization",r@Estimate,r@StdError,k,r@Heter.Stat[1])
  if (with_egger_wm && k>=3) {
    e <- MendelianRandomization::mr_egger(o, distribution="t-dist"); add(set,outcome,"MR-Egger slope","MendelianRandomization",e@Estimate,e@StdError.Est,k,e@Intercept)
    add(set,outcome,"MR-Egger intercept","MendelianRandomization",e@Intercept,e@StdError.Int,k,e@Pvalue.Int)
    m <- MendelianRandomization::mr_median(o, weighting="weighted", iterations=10000, seed=20261213); add(set,outcome,"Weighted median","MendelianRandomization",m@Estimate,m@StdError,k)
  }
}
OUTS <- c("FinnGen_I9_CHD","FinnGen_I9_STR","FinnGen_I9_MI_STRICT","Aragam2022_CAD")
SETS <- c("cisLPA_r2lt0.01"="cisLPA_r2<0.01","cisLPA_r2lt0.1"="cisLPA_r2<0.1","genomewide_r2lt0.01"="genomewide_r2<0.01")
for (o in OUTS) for (s in names(SETS)) {
  f <- paste0(A,"instruments_",o,"_",s,".tsv"); if (file.exists(f)) est_sets(f, SETS[[s]], o)
}
# genome-wide without APOE (chr19)
for (o in OUTS) { f <- paste0(A,"instruments_",o,"_genomewide_r2lt0.01.tsv"); d <- read.delim(f); d <- d[d$locus!="APOE",]
  r <- MendelianRandomization::mr_ivw(mrp(d$bx,d$sx,d$by,d$sy), model="random"); add("genomewide_noAPOE_r2<0.01",o,"IVW (random effects)","MendelianRandomization",r@Estimate,r@StdError,nrow(d),r@Heter.Stat[1]) }
# single variant Wald ratio
for (o in OUTS) { d <- read.delim(paste0(A,"instruments_",o,"_cisLPA_r2lt0.01.tsv")); s <- d[d$rsid=="rs10455872",]
  if (nrow(s)==1) { r <- MendelianRandomization::mr_ivw(mrp(s$bx,s$sx,s$by,s$sy), model="fixed"); add("single:rs10455872",o,"Wald ratio","MendelianRandomization",s$by/s$bx,s$sy/abs(s$bx),1) } }
# outlier-removed IVW: outlier sets recomputed independently (Bonferroni radial-Q contribution; Cook's distance)
for (o in c("FinnGen_I9_CHD","FinnGen_I9_STR","FinnGen_I9_MI_STRICT","Aragam2022_CAD")) {
  d <- read.delim(paste0(A,"instruments_",o,"_cisLPA_r2lt0.01.tsv")); k <- nrow(d)
  ivw0 <- MendelianRandomization::mr_ivw(mrp(d$bx,d$sx,d$by,d$sy), model="random")@Estimate
  q <- (d$bx/d$sy)^2*(d$by/d$bx-ivw0)^2; qp <- pchisq(q,1,lower.tail=FALSE); outq <- qp < 0.05/k
  fit <- lm(by ~ 0 + bx, data=d, weights=1/d$sy^2); cd <- cooks.distance(fit); outc <- cd > 4/k
  for (nm in c("Q","Cook")) { keep <- !(if (nm=="Q") outq else outc); dd <- d[keep,]
    r <- MendelianRandomization::mr_ivw(mrp(dd$bx,dd$sx,dd$by,dd$sy), model="random")
    add(paste0("cisLPA_r2<0.01_",nm,"-outliers-removed"),o,"IVW (random effects)","MendelianRandomization",r@Estimate,r@StdError,nrow(dd),NA,note=paste(d$rsid[!keep],collapse=";")) }
}
# ---------- LD matrices from PLINK, signed to the exposure effect allele ----------
ldmat <- function(ids, alleles) {
  tmp <- tempfile(); writeLines(ids, paste0(tmp,".ids")); write.table(data.frame(ids,alleles),paste0(tmp,".a1"),quote=FALSE,row.names=FALSE,col.names=FALSE,sep="\t")
  system2(PLINK, c("--bfile",LDREF,"--extract",paste0(tmp,".ids"),"--a1-allele",paste0(tmp,".a1"),"2","1","--r","square","--out",tmp), stdout=FALSE, stderr=FALSE)
  R <- as.matrix(read.table(paste0(tmp,".ld"))); bim <- read.delim(paste0(LDREF,".bim"),header=FALSE); ord <- bim$V2[bim$V2 %in% ids]
  dimnames(R) <- list(ord,ord); R[ids,ids]
}
ld_ivw <- function(d, set, o, label) {
  R <- ldmat(d$ldid, d$alt); ob <- MendelianRandomization::mr_input(bx=d$bx,bxse=d$sx,by=d$by,byse=d$sy,correlation=R)
  r <- MendelianRandomization::mr_ivw(ob, model="random", correl=TRUE); add(set,o,label,"MendelianRandomization",r@Estimate,r@StdError,nrow(d),r@Heter.Stat[1],note=sprintf("max|r|=%.4f",max(abs(R[upper.tri(R)])))) }
for (o in c("FinnGen_I9_CHD","FinnGen_I9_STR","FinnGen_I9_MI_STRICT")) {
  d <- read.delim(paste0(A,"instruments_",o,"_cisLPA_r2lt0.01.tsv")); ld_ivw(d,"cisLPA_r2<0.01 (68, full LD matrix)",o,"LD-aware IVW (correl=TRUE)") }
# ---------- Part 2: independent selection pipeline (TwoSampleMR harmonisation, ieugwasr/PLINK clumping, MR package estimators) ----------
nm <- c("variant","minor_allele","minor_AF","lowconf","n","AC","ytx","beta","se","tstat","pval","variant2","chr","pos","ref","alt","rsid","info")
ex <- read.delim(paste0(D,"neale_lpa_exposure_filtered.tsv"), header=FALSE, skip=1, col.names=nm, quote="", stringsAsFactors=FALSE)
ex <- ex[ex$minor_AF>=0.01 & ex$info>=0.8 & ex$pval<5e-8,]; ex$chr <- as.character(ex$chr)
ex$locus <- ifelse(ex$chr=="6" & ex$pos>=157500000 & ex$pos<=164000000,"LPA",ifelse(ex$chr=="19","APOE","chr1")); ex$ldid <- paste0(ex$chr,":",ex$pos); ex$z <- ex$beta/ex$se
ex$eaf <- NA_real_  # not needed: palindromic variants are dropped (action = 3)
exd <- format_data(ex, type="exposure", snp_col="rsid", beta_col="beta", se_col="se", effect_allele_col="alt", other_allele_col="ref", pval_col="pval", samplesize_col="n", chr_col="chr", pos_col="pos", phenotype_col="locus")
exd$exposure <- "Lp(a)"; exd$id.exposure <- "lpa"; exd$ldid <- ex$ldid[match(exd$SNP, ex$rsid)]; exd$z <- ex$z[match(exd$SNP, ex$rsid)]; exd$locus <- ex$locus[match(exd$SNP, ex$rsid)]
load_out <- function(o) {
  if (startsWith(o,"FinnGen")) { ep <- sub("^FinnGen_","",o); x <- read.delim(paste0(D,"finngen_R12_",ep,"_matched2.tsv"), check.names=FALSE, stringsAsFactors=FALSE)
    x <- x[!grepl(",",x$rsids),]; format_data(x, type="outcome", snp_col="rsids", beta_col="beta", se_col="sebeta", effect_allele_col="alt", other_allele_col="ref", eaf_col="af_alt") }
  else { x <- read.delim(paste0(D,"aragam_lpa_matched.tsv"), stringsAsFactors=FALSE); format_data(x, type="outcome", snp_col="rsid", beta_col="by", se_col="sy", effect_allele_col="ea", other_allele_col="oa") } }
bimids <- read.delim(paste0(LDREF,".bim"),header=FALSE)$V2
clump_set <- function(dat, r2) { dd <- dat[dat$ldid %in% bimids,]; dd$P <- 10^(-abs(dd$z)/10)
  keep <- ld_clump(data.frame(rsid=dd$ldid, pval=dd$P, id="x", stringsAsFactors=FALSE), clump_kb=2000, clump_r2=r2, clump_p=1, bfile=LDREF, plink_bin=PLINK)
  dd[dd$ldid %in% keep$rsid,] }
INDEP <- list()
for (o in OUTS) {
  od <- load_out(o); h <- harmonise_data(exd, od, action=3); h <- h[h$mr_keep,]
  hl <- h[h$locus=="LPA",]
  for (spec in list(list("cisLPA_r2<0.01",hl,0.01),list("cisLPA_r2<0.1",hl,0.1),list("genomewide_r2<0.01",h,0.01))) {
    set <- spec[[1]]; c1 <- clump_set(spec[[2]], spec[[3]]); INDEP[[paste(o,set)]] <- c1$SNP
    if (nrow(c1) < 3) next
    ob <- mrp(c1$beta.exposure,c1$se.exposure,c1$beta.outcome,c1$se.outcome); k <- nrow(c1)
    r <- MendelianRandomization::mr_ivw(ob, model="random"); add(set,o,"IVW (random effects)","MendelianRandomization [independent selection]",r@Estimate,r@StdError,k,r@Heter.Stat[1])
    e <- MendelianRandomization::mr_egger(ob, distribution="t-dist"); add(set,o,"MR-Egger slope","MendelianRandomization [independent selection]",e@Estimate,e@StdError.Est,k)
    m <- MendelianRandomization::mr_median(ob, weighting="weighted", iterations=10000, seed=20261213); add(set,o,"Weighted median","MendelianRandomization [independent selection]",m@Estimate,m@StdError,k)
    tm <- mr(c1, method_list=c("mr_ivw","mr_egger_regression","mr_weighted_median"))
    lk <- c("Inverse variance weighted"="IVW (random effects)","MR Egger"="MR-Egger slope","Weighted median"="Weighted median")
    for (i in seq_len(nrow(tm))) add(set,o,lk[[tm$method[i]]],"TwoSampleMR [independent selection]",tm$b[i],tm$se[i],k)
  }
}
write.csv(data.frame(key=rep(names(INDEP),lengths(INDEP)), rsid=unlist(INDEP)), paste0(V,"out/independent_selected_sets.csv"), row.names=FALSE)
write.csv(do.call(rbind,RES), paste0(V,"out/R_results_part12.csv"), row.names=FALSE)
cat("part 1-2 done:", length(RES), "rows\n")
