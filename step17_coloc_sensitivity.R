suppressMessages({ library(data.table); library(coloc) })
args <- commandArgs(trailingOnly = TRUE)
organ <- args[1]; inp <- args[2]; outp <- args[3]; outfile <- args[4]

d <- fread(inp, sep = "\t", quote = "")
o <- fread(outp, sep = "\t", quote = "")
o <- o[note == "ok"]
setkey(o, gene)

genes <- intersect(unique(d$gene), o$gene)
cat(sprintf("[load] %s: %d genes with coloc results\n", organ, length(genes)))

p12s <- c(1e-6, 1e-5, 1e-4)
res <- list()
for (g in genes) {
  gd <- unique(d[gene == g], by = "snp")
  gd <- gd[!is.na(beta_t) & !is.na(se_t) & !is.na(beta_b) & !is.na(se_b) &
             se_t > 0 & se_b > 0 & !is.na(N_t) & !is.na(N_b) &
             maf_t > 0 & maf_t < 1 & maf_b > 0 & maf_b < 1]
  if (nrow(gd) < 50) next
  d1 <- list(snp = as.character(gd$snp), beta = gd$beta_t, varbeta = gd$se_t^2,
             N = as.numeric(gd$N_t), MAF = gd$maf_t, type = "quant")
  d2 <- list(snp = as.character(gd$snp), beta = gd$beta_b, varbeta = gd$se_b^2,
             N = as.numeric(gd$N_b), MAF = gd$maf_b, type = "quant")
  row <- list(gene = g)
  for (p in p12s) {
    r <- tryCatch(suppressWarnings({ junk <- capture.output(cc <- coloc.abf(d1, d2, p12 = p)); cc }),
                  error = function(e) NULL)
    if (is.null(r)) { row[[paste0("H3_", p)]] <- NA; row[[paste0("H4_", p)]] <- NA; next }
    s <- r$summary
    row[[paste0("H3_", p)]] <- as.numeric(s["PP.H3.abf"])
    row[[paste0("H4_", p)]] <- as.numeric(s["PP.H4.abf"])
  }
  res[[g]] <- row
}
out <- rbindlist(res, fill = TRUE)
fwrite(out, outfile, sep = "\t")

cat("\n各先验下的 H3>=0.8 比例:\n")
for (p in p12s) {
  col <- paste0("H3_", p)
  v <- out[[col]]
  cat(sprintf("  p12=%.0e : H3>=0.8 占 %.1f%%  (n=%d)\n", p, 100 * mean(v >= 0.8, na.rm = TRUE), sum(!is.na(v))))
}
k1 <- paste0("H3_", 1e-6); k2 <- paste0("H3_", 1e-4)
a <- out[[k1]] >= 0.8; b <- out[[k2]] >= 0.8
ok <- !is.na(a) & !is.na(b)
cat(sprintf("\n先验从 1e-6 变到 1e-4 时, H3 判定翻转比例: %.2f%%  (n=%d)\n",
            100 * mean(a[ok] != b[ok]), sum(ok)))
cat(sprintf("[saved] %s\n", outfile))
