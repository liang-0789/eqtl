suppressMessages({ library(data.table); library(coloc) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: Rscript step6_coloc_run.R <in.tsv> <out.tsv> [p12]")
infile <- args[1]; outfile <- args[2]
p12 <- if (length(args) >= 3) as.numeric(args[3]) else 1e-5
dir.create(dirname(outfile), showWarnings = FALSE, recursive = TRUE)

d <- fread(infile, sep = "\t", quote = "")
cat(sprintf("[load] %d rows, %d genes\n", nrow(d), length(unique(d$gene))))

res <- list()
for (g in unique(d$gene)) {
  gd <- d[gene == g]
  gd <- gd[!is.na(beta_t) & !is.na(se_t) & !is.na(beta_b) & !is.na(se_b) &
             se_t > 0 & se_b > 0 & maf_t > 0 & maf_t < 1 & maf_b > 0 & maf_b < 1 &
             !is.na(maf_t) & !is.na(maf_b) & !is.na(N_t) & !is.na(N_b)]
  base <- data.table(gene = g, ensg = gd$ensg[1], tissue = gd$tissue[1], sign_disc = gd$sign_disc[1])
  gd <- unique(gd, by = "snp")
  if (nrow(gd) < 50) {
    res[[g]] <- cbind(base, data.table(nsnps = nrow(gd), PP.H0 = NA, PP.H1 = NA,
                                       PP.H2 = NA, PP.H3 = NA, PP.H4 = NA, note = "too_few"))
    next
  }
  d1 <- list(snp = as.character(gd$snp), beta = gd$beta_t, varbeta = gd$se_t^2,
             N = as.numeric(gd$N_t), MAF = gd$maf_t, type = "quant")
  d2 <- list(snp = as.character(gd$snp), beta = gd$beta_b, varbeta = gd$se_b^2,
             N = as.numeric(gd$N_b), MAF = gd$maf_b, type = "quant")
  r <- tryCatch(suppressWarnings({
    junk <- capture.output(cc <- coloc.abf(d1, d2, p12 = p12))
    cc
  }), error = function(e) NULL)
  if (is.null(r)) {
    res[[g]] <- cbind(base, data.table(nsnps = nrow(gd), PP.H0 = NA, PP.H1 = NA,
                                       PP.H2 = NA, PP.H3 = NA, PP.H4 = NA, note = "coloc_error"))
    next
  }
  s <- r$summary
  res[[g]] <- cbind(base, data.table(
    nsnps = as.integer(s["nsnps"]),
    PP.H0 = as.numeric(s["PP.H0.abf"]), PP.H1 = as.numeric(s["PP.H1.abf"]),
    PP.H2 = as.numeric(s["PP.H2.abf"]), PP.H3 = as.numeric(s["PP.H3.abf"]),
    PP.H4 = as.numeric(s["PP.H4.abf"]), note = "ok"))
}
out <- rbindlist(res, fill = TRUE)
setorder(out, -PP.H4)
fwrite(out, outfile, sep = "\t")
ok <- out[note == "ok"]
cat(sprintf("[done] %d genes ok; H4>=0.8: %d ; H3>=0.8: %d  -> %s\n",
            nrow(ok), sum(ok$PP.H4 >= 0.8, na.rm = TRUE),
            sum(ok$PP.H3 >= 0.8, na.rm = TRUE), outfile))
