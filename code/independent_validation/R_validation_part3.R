
.libPaths(c("~/Rlib", .libPaths()))
suppressPackageStartupMessages({library(MendelianRandomization); library(TwoSampleMR); library(ieugwasr); library(MRPRESSO); library(dplyr)})
B <- "/workspace/lpa-horizon/v4build/"; A <- paste0(B,"analysis/"); D <- paste0(B,"data/"); V <- paste0(B,"valid/"); VW <- paste0(B,"v3work/locked/")
PLINK <- "/usr/bin/plink1.9"; LDREF <- paste0(D,"ld/ldref")
RES <- list(); add <- function(set, outcome, estimator, package, beta, se, k, extra=NA_real_, note="") RES[[length(RES)+1]] <<- data.frame(set=set, outcome=outcome, estimator=estimator, package=package, beta=beta, se=se, k=k, extra=extra, note=note, stringsAsFactors=FALSE)
MR <- function(f,...) get(f, envir=asNamespace("MendelianRandomization"))(...)
mrp <- function(bx,sx,by,sy) MR("mr_input", bx=bx,bxse=sx,by=by,byse=sy)
# --- MR-PRESSO (R package MRPRESSO), 10,000 simulations, outlier threshold 0.05
for (o in c("FinnGen_I9_CHD","FinnGen_I9_STR","FinnGen_I9_MI_STRICT")) {
  d <- read.delim(paste0(A,"instruments_",o,"_cisLPA_r2lt0.01.tsv")); set.seed(20261221)
  p <- suppressWarnings(mr_presso(BetaOutcome="by", BetaExposure="bx", SdOutcome="sy", SdExposure="sx", OUTLIERtest=TRUE, DISTORTIONtest=TRUE, data=d, NbDistribution=10000, SignifThreshold=0.05))
  mm <- p$"Main MR results"; gp <- p$"MR-PRESSO results"$"Global Test"$Pvalue
  add("MR-PRESSO raw",o,"IVW (random effects)","MRPRESSO",mm[1,"Causal Estimate"],mm[1,"Sd"],nrow(d),gp)
  oi <- p$"MR-PRESSO results"$"Distortion Test"$"Outliers Indices"
  if (!is.null(oi) && !all(is.na(oi)) && nrow(mm)>1) add("MR-PRESSO outlier-corrected",o,"IVW (random effects)","MRPRESSO",mm[2,"Causal Estimate"],mm[2,"Sd"],nrow(d)-length(oi),p$"MR-PRESSO results"$"Distortion Test"$Pvalue,note=paste(d$rsid[oi],collapse=";"))
  else add("MR-PRESSO outlier-corrected",o,"IVW (random effects)","MRPRESSO",NA,NA,nrow(d),NA,note="no outliers")
}
# --- ischemic stroke (GIGASTROKE, MEGASTROKE) with the custom instrument tables
for (nm in c("GIGASTROKE","MEGASTROKE")) { d <- read.delim(paste0(VW,"stroke_",nm,"_instruments.tsv")); o <- mrp(d$bx,d$sx,d$by,d$sy)
  r <- MR("mr_ivw",o,model="random"); add(paste0("ischemic stroke ",nm),"ischemic_stroke","IVW (random effects)","MendelianRandomization",r@Estimate,r@StdError,nrow(d),r@Heter.Stat[1]) }
# --- LDL-C -> CHD (primary instrument set for the LDL-based share)
d <- read.delim(paste0(VW,"ldl_instruments_LD_clumping_r2lt0.001_10_Mb.tsv")); o <- mrp(d$bx,d$se_ldl,d$by,d$sy)
r <- MR("mr_ivw",o,model="random"); add("LDL-C r2<0.001 10Mb","FinnGen_I9_CHD","IVW (random effects)","MendelianRandomization",r@Estimate,r@StdError,nrow(d),r@Heter.Stat[1])
e <- MR("mr_egger",o,distribution="t-dist"); add("LDL-C r2<0.001 10Mb","FinnGen_I9_CHD","MR-Egger slope","MendelianRandomization",e@Estimate,e@StdError.Est,nrow(d),e@Intercept)
m <- MR("mr_median",o,weighting="weighted",iterations=10000,seed=20261216); add("LDL-C r2<0.001 10Mb","FinnGen_I9_CHD","Weighted median","MendelianRandomization",m@Estimate,m@StdError,nrow(d))
# --- multivariable MR (instrument matrices exported from the custom pipeline)
for (o in c("FinnGen_I9_CHD","FinnGen_I9_STR","FinnGen_I9_MI_STRICT")) {
  d <- read.delim(paste0(V,"in/mvmr_matrix_",o,".tsv"))
  for (spec in list(c("lpa","apob"),c("lpa","ldl"),c("lpa","apob","ldl"))) {
    bx <- as.matrix(d[,paste0("b_",spec)]); sx <- as.matrix(d[,paste0("se_",spec)])
    mv <- MR("mr_mvivw", MR("mr_mvinput",bx=bx,bxse=sx,by=d$by,byse=d$sy,exposure=spec), model="random")
    for (i in seq_along(spec)) add(paste0("MVMR ",paste(spec,collapse="+")),o,paste0("MVMR IVW: ",spec[i]),"MendelianRandomization",mv@Estimate[i],mv@StdError[i],nrow(d),mv@Heter.Stat[1]) }
  d1 <- mrp(d$b_lpa,d$se_lpa,d$by,d$sy); r <- MR("mr_ivw",d1,model="random"); add("MVMR univariable, same instruments",o,"IVW (random effects)","MendelianRandomization",r@Estimate,r@StdError,nrow(d),r@Heter.Stat[1])
}
# --- LD-aware IVW on top-40 variants chosen by independent clumping at r2<0.2 (2 Mb), signed LD from PLINK
nm <- c("variant","minor_allele","minor_AF","lowconf","n","AC","ytx","beta","se","tstat","pval","variant2","chr","pos","ref","alt","rsid","info")
ex <- read.delim(paste0(D,"neale_lpa_exposure_filtered.tsv"), header=FALSE, skip=1, col.names=nm, quote="", stringsAsFactors=FALSE)
ex <- ex[ex$minor_AF>=0.01 & ex$info>=0.8 & ex$pval<5e-8,]; ex$chr <- as.character(ex$chr)
ex$locus <- ifelse(ex$chr=="6" & ex$pos>=157500000 & ex$pos<=164000000,"LPA","other"); ex$ldid <- paste0(ex$chr,":",ex$pos); ex$z <- ex$beta/ex$se
exd <- format_data(ex, type="exposure", snp_col="rsid", beta_col="beta", se_col="se", effect_allele_col="alt", other_allele_col="ref", pval_col="pval", samplesize_col="n")
exd$exposure <- "Lp(a)"; exd$id.exposure <- "lpa"; exd$ldid <- ex$ldid[match(exd$SNP,ex$rsid)]; exd$z <- ex$z[match(exd$SNP,ex$rsid)]; exd$locus <- ex$locus[match(exd$SNP,ex$rsid)]; exd$alt <- ex$alt[match(exd$SNP,ex$rsid)]
bimids <- read.delim(paste0(LDREF,".bim"),header=FALSE)$V2
ldmat <- function(ids, alleles) {
  tmp <- tempfile(); writeLines(ids, paste0(tmp,".ids")); write.table(data.frame(ids,alleles),paste0(tmp,".a1"),quote=FALSE,row.names=FALSE,col.names=FALSE,sep="\t")
  system2(PLINK, c("--bfile",LDREF,"--extract",paste0(tmp,".ids"),"--a1-allele",paste0(tmp,".a1"),"2","1","--r","square","--out",tmp), stdout=FALSE, stderr=FALSE)
  R <- as.matrix(read.table(paste0(tmp,".ld"))); bim <- read.delim(paste0(LDREF,".bim"),header=FALSE); ord <- bim$V2[bim$V2 %in% ids]; dimnames(R) <- list(ord,ord); R[ids,ids] }
for (o in c("FinnGen_I9_CHD","FinnGen_I9_STR","FinnGen_I9_MI_STRICT","Aragam2022_CAD")) {
  if (startsWith(o,"FinnGen")) { ep <- sub("^FinnGen_","",o); x <- read.delim(paste0(D,"finngen_R12_",ep,"_matched2.tsv"), check.names=FALSE, stringsAsFactors=FALSE); x <- x[!grepl(",",x$rsids),]
    od <- format_data(x, type="outcome", snp_col="rsids", beta_col="beta", se_col="sebeta", effect_allele_col="alt", other_allele_col="ref", eaf_col="af_alt") }
  else { x <- read.delim(paste0(D,"aragam_lpa_matched.tsv"), stringsAsFactors=FALSE); od <- suppressWarnings(format_data(x, type="outcome", snp_col="rsid", beta_col="by", se_col="sy", effect_allele_col="ea", other_allele_col="oa")) }
  h <- suppressWarnings(harmonise_data(exd, od, action=3)); h <- h[h$mr_keep & h$locus=="LPA" & h$ldid %in% bimids,]; h$P <- 10^(-abs(h$z)/10)
  keep <- ld_clump(data.frame(rsid=h$ldid,pval=h$P,id="x",stringsAsFactors=FALSE), clump_kb=2000, clump_r2=0.2, clump_p=1, bfile=LDREF, plink_bin=PLINK)
  c2 <- h[h$ldid %in% keep$rsid,]; c2 <- c2[order(-abs(c2$z)),][1:min(40,nrow(c2)),]
  R <- ldmat(c2$ldid, c2$alt); ob <- MR("mr_input",bx=c2$beta.exposure,bxse=c2$se.exposure,by=c2$beta.outcome,byse=c2$se.outcome,correlation=R)
  r <- MR("mr_ivw",ob,model="random",correl=TRUE); add("cisLPA_top40_r2<0.2_LDcorrected",o,"LD-aware IVW (correl=TRUE)","MendelianRandomization [independent selection]",r@Estimate,r@StdError,nrow(c2),r@Heter.Stat[1])
  write.csv(data.frame(o=o,rsid=c2$SNP), paste0(V,"out/top40_",o,".csv"), row.names=FALSE)
}
write.csv(do.call(rbind,RES), paste0(V,"out/R_results_part3.csv"), row.names=FALSE)
cat("part 3 done:", length(RES), "rows\n")
cat(paste(capture.output(sessionInfo())[1:3], collapse="\n"), "\n"); cat("MendelianRandomization", as.character(packageVersion("MendelianRandomization")), "| TwoSampleMR", as.character(packageVersion("TwoSampleMR")), "| ieugwasr", as.character(packageVersion("ieugwasr")), "| MRPRESSO", as.character(packageVersion("MRPRESSO")), "\n")
