#!/usr/bin/env Rscript

suppressMessages(library(data.table))

.project_root <- function() {
  a <- commandArgs(FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  d <- if (length(f)) dirname(normalizePath(f)) else getwd()
  if (basename(d) == "scripts") dirname(d) else d
}
REF  <- Sys.getenv("FIBROQTL_REF", unset = file.path(.project_root(), "ref"))
args <- commandArgs(trailingOnly = TRUE)
getarg <- function(k, d) {
  h <- grep(paste0("^--", k, "="), args, value = TRUE)
  if (length(h)) sub(paste0("^--", k, "="), "", h[1]) else d
}
WORK <- getarg("work", file.path(REF, "susie"))
RES  <- Sys.getenv("FIBROQTL_RES", unset = file.path(.project_root(), "results"))
OUTD <- file.path(WORK, "out_hypr")
dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)

WIN      <- as.numeric(getarg("win", "100000"))
MAXSNP   <- as.integer(getarg("maxsnp", "400"))
loci_sel <- getarg("loci", "ALL")
SHARD    <- getarg("shard", "1/1")
THRESH   <- as.numeric(getarg("thresh", "0.8"))
OUTF     <- getarg("out", file.path(OUTD, "hypr_results.tsv"))

loci <- fread(file.path(WORK, "loci.tsv"), sep = "\t", data.table = FALSE)
if (!"coloc_pp" %in% names(loci)) stop("loci.tsv 缺少 coloc_pp 列")
lead <- fread(file.path(RES, "lead_ld_pairs.tsv"), sep = "\t", data.table = FALSE)
lead <- lead[, c("layer", "pair", "gene", "pos19_a", "pos19_b", "r2")]
loci <- merge(loci, lead, by = c("layer", "pair", "gene"), all.x = TRUE)
if (loci_sel != "ALL") loci <- loci[loci$locus_id %in% strsplit(loci_sel, ",")[[1]], ]
sp <- as.integer(strsplit(SHARD, "/")[[1]])
if (sp[2] > 1) loci <- loci[seq(sp[1], nrow(loci), by = sp[2]), ]

COLS <- c("locus_id", "layer", "pair", "gene", "ld_bin", "pp_orig",
          "n_snp_used", "hypr_pp", "hypr_regional", "hypr_cand_snp",
          "hypr_exp_by_snp", "hypr_call", "note")
if (!file.exists(OUTF)) writeLines(paste(COLS, collapse = "\t"), OUTF)
cat(sprintf("[input] loci=%d  win=%.0f  maxsnp=%d  shard=%s\n",
            nrow(loci), WIN, MAXSNP, SHARD))

t00 <- Sys.time()
for (i in seq_len(nrow(loci))) {
  m <- loci[i, ]
  row <- as.list(rep(NA, length(COLS))); names(row) <- COLS
  row$locus_id <- m$locus_id; row$layer <- m$layer; row$pair <- m$pair
  row$gene <- m$gene; row$ld_bin <- m$ld_bin; row$pp_orig <- m$coloc_pp
  row$note <- NA_character_

  ss_p <- file.path(WORK, "ss", paste0(m$locus_id, ".tsv"))
  if (!file.exists(ss_p)) {
    row$note <- "missing_input"
    fwrite(as.data.frame(row), OUTF, sep = "\t", append = TRUE, col.names = FALSE)
    next
  }
  tryCatch({
    ss <- fread(ss_p, sep = "\t", data.table = FALSE)
    need <- c("rsid", "pos19", "beta_t", "se_t", "beta_b", "se_b")
    if (!all(need %in% names(ss))) stop("ss_missing_cols")
    ok <- is.finite(ss$beta_t) & is.finite(ss$se_t) & ss$se_t > 0 &
          is.finite(ss$beta_b) & is.finite(ss$se_b) & ss$se_b > 0
    ss <- ss[ok, ]
    if (nrow(ss) < 50) { row$note <- "too_few_snp"; stop("too_few_snp") }

    lo <- min(m$pos19_a, m$pos19_b, na.rm = TRUE) - WIN
    hi <- max(m$pos19_a, m$pos19_b, na.rm = TRUE) + WIN
    ctr <- (m$pos19_a + m$pos19_b) / 2
    w <- if (is.finite(lo) && is.finite(hi)) ss$pos19 >= lo & ss$pos19 <= hi else rep(TRUE, nrow(ss))
    ss <- ss[w, ]
    if (nrow(ss) > MAXSNP) ss <- ss[order(abs(ss$pos19 - ctr))[1:MAXSNP], ]
    if (nrow(ss) < 50) { row$note <- "too_few_snp_win"; stop("too_few_snp_win") }
    row$n_snp_used <- nrow(ss)

    b <- cbind(ss$beta_t, ss$beta_b)
    s <- cbind(ss$se_t, ss$se_b)
    rownames(b) <- rownames(s) <- ss$rsid
    tn <- strsplit(m$pair, "_vs_")[[1]]
    if (length(tn) != 2) tn <- c("trait1", "trait2")

    hr <- hyprcoloc::hyprcoloc(b, s, trait.names = tn, snp.id = ss$rsid,
                               bb.alg = FALSE)
    rd <- hr$results
    joint <- rd[rd$traits == paste(tn, collapse = " & "), , drop = FALSE]
    if (nrow(joint) == 0) joint <- rd[1, , drop = FALSE]
    row$hypr_pp <- joint$posterior_prob[1]
    row$hypr_regional <- joint$regional_prob[1]
    row$hypr_cand_snp <- joint$candidate_snp[1]
    row$hypr_exp_by_snp <- joint$posterior_explained_by_snp[1]
    row$hypr_call <- if (is.finite(row$hypr_pp) && row$hypr_pp >= THRESH) "shared" else "not_shared"
    "ok"
  }, error = function(e) {
    if (is.na(row$note)) row$note <- paste0("err:", substr(conditionMessage(e), 1, 80))
    "err"
  })

  fwrite(as.data.frame(row), OUTF, sep = "\t", append = TRUE, col.names = FALSE)
  if (i %% 20 == 0 || i == nrow(loci)) {
    el <- as.numeric(difftime(Sys.time(), t00, units = "mins"))
    cat(sprintf("  ... %d/%d  %.1f min  最近: %s pp=%s (%s)\n",
                i, nrow(loci), el, row$locus_id,
                ifelse(is.na(row$hypr_pp), "NA", sprintf("%.3f", row$hypr_pp)),
                ifelse(is.na(row$hypr_call), "NA", row$hypr_call)))
  }
}
cat(sprintf("[done] %d loci -> %s\n", nrow(loci), OUTF))
