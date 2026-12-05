suppressMessages({library(coloc); library(data.table)})

base <- "./smr_tool"
rc <- fread(file.path(base,"RC_subset.tsv"), data.table=FALSE)

genes <- list(
  CWF19L1 = list(f="CWF19L1_LV.txt", n=450),
  CSK     = list(f="CSK_LV.txt",     n=450),
  THOP1   = list(f="THOP1_LV.txt",   n=450)
)

res_all <- list()
for (g in names(genes)) {
  cat("\n====================", g, "====================\n")
  e <- fread(file.path(base, genes[[g]]$f), data.table=FALSE)
  colnames(e)[1] <- "rsid"
  d <- merge(e, rc, by="rsid")
  d <- d[!duplicated(d$rsid), ]
  d <- d[complete.cases(d$b, d$SE, d$beta, d$se, d$Freq, d$eaf), ]
  n0 <- nrow(d)

  # allele harmonisation: keep SNPs whose alleles match (either orientation)
  keep <- (d$A1==d$effect_allele & d$A2==d$other_allele) |
          (d$A1==d$other_allele  & d$A2==d$effect_allele)
  d <- d[keep, ]
  # flip eQTL beta when the effect allele is A2 in the eQTL
  d$b_flip <- ifelse(d$A1==d$other_allele & d$A2==d$effect_allele, -d$b, d$b)
  cat("merged SNPs:", n0, " -> after allele match:", nrow(d), "\n")

  d1 <- list(beta=d$b_flip, varbeta=d$SE^2, snp=d$rsid, MAF=d$Freq,
             N=genes[[g]]$n, type="quant")
  d2 <- list(beta=d$beta,  varbeta=d$se^2, snp=d$rsid, MAF=d$eaf,
             N=d$N, type="quant")

  r <- coloc.abf(d1, d2)
  cat("--- SNP counts ---\n")
  cat("eQTL:", r$summary["nsnps"], "\n")
  cat("PP.H0=", signif(r$summary["PP.H0.abf"],4),
      " PP.H1=", signif(r$summary["PP.H1.abf"],4),
      " PP.H2=", signif(r$summary["PP.H2.abf"],4),
      " PP.H3=", signif(r$summary["PP.H3.abf"],4),
      " PP.H4=", signif(r$summary["PP.H4.abf"],4), "\n", sep="")
  top <- r$results[order(-r$results$SNP.PP.H4), ][1:3, c("snp","SNP.PP.H4")]
  print(top, row.names=FALSE)
  res_all[[g]] <- data.frame(gene=g, nsnps=r$summary["nsnps"],
                             PPH0=r$summary["PP.H0.abf"], PPH1=r$summary["PP.H1.abf"],
                             PPH2=r$summary["PP.H2.abf"], PPH3=r$summary["PP.H3.abf"],
                             PPH4=r$summary["PP.H4.abf"], top_snp=top$snp[1])
}
out <- do.call(rbind, res_all)
fwrite(out, file.path(base,"LV_coloc_results.csv"))
cat("\n===== SUMMARY =====\n"); print(out, row.names=FALSE)
