#!/usr/bin/env Rscript

suppressMessages({
  library(coloc)
  library(susieR)
  library(data.table)
})

.project_root <- function() {
  a <- commandArgs(FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  d <- if (length(f)) dirname(normalizePath(f)) else getwd()
  if (basename(d) == "scripts") dirname(d) else d
}
REF  <- Sys.getenv("FIBROQTL_REF", unset = file.path(.project_root(), "ref"))
WORK <- file.path(REF, "susie")
getarg0 <- function(k, d) {
  h <- grep(paste0("^--", k, "="), commandArgs(trailingOnly = TRUE), value = TRUE)
  if (length(h)) sub(paste0("^--", k, "="), "", h[1]) else d
}
WORK <- getarg0("work", WORK)
RES  <- Sys.getenv("FIBROQTL_RES", unset = file.path(.project_root(), "results"))
OUTD <- file.path(WORK, "out")
dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)

args <- commandArgs(trailingOnly = TRUE)
getarg <- function(k, d) {
  h <- grep(paste0("^--", k, "="), args, value = TRUE)
  if (length(h)) sub(paste0("^--", k, "="), "", h[1]) else d
}
loci_sel <- getarg("loci", "ALL")
WIN      <- as.numeric(getarg("win", "100000"))
MAXSNP   <- as.integer(getarg("maxsnp", "800"))

loci <- fread(file.path(WORK, "loci.tsv"), sep = "\t", data.table = FALSE)
lead <- fread(file.path(RES, "lead_ld_pairs.tsv"), sep = "\t", data.table = FALSE)
lead <- lead[, c("layer", "pair", "gene", "pos19_a", "pos19_b", "r2")]
loci <- merge(loci, lead, by = c("layer", "pair", "gene"), all.x = TRUE)
if (loci_sel != "ALL") loci <- loci[loci$locus_id %in% strsplit(loci_sel, ",")[[1]], ]
SHARD <- getarg("shard", "1/1")
sp <- as.integer(strsplit(SHARD, "/")[[1]])
if (sp[2] > 1) loci <- loci[seq(sp[1], nrow(loci), by = sp[2]), ]
OUTF <- getarg("out", "")
cat(sprintf("[input] loci=%d  win=%.0f  maxsnp=%d  shard=%s\n",
            nrow(loci), WIN, MAXSNP, SHARD))

COLS <- c("locus_id", "layer", "pair", "gene", "ld_bin", "pp_orig_fullwin", "r2_lead",
          "chrom", "pos_a", "pos_b", "n_snp_win", "n_snp_used",
          "abf_win_H3", "abf_win_H4", "abf_win_main", "abf_win_nsnps",
          "n_cs1", "n_cs2", "n_cs_pairs", "h4_gt08_pairs", "h4_gt08_samesnp",
          "cs1_max_purity", "cs2_max_purity",
          "susie_max_H3", "susie_max_H4",
          "susie_max_pair", "susie_main", "call_change", "note")
res_file <- if (nzchar(OUTF)) OUTF else file.path(OUTD, "susie_results.tsv")
if (!file.exists(res_file)) writeLines(paste(COLS, collapse = "\t"), res_file)

t00 <- Sys.time()
for (i in seq_len(nrow(loci))) {
  m <- loci[i, ]
  lid <- m$locus_id
  ss_p  <- file.path(WORK, "ss", paste0(lid, ".tsv"))
  raw_p <- file.path(WORK, "geno", paste0(lid, ".raw"))
  row <- as.list(rep(NA, length(COLS)))
  names(row) <- COLS
  row$locus_id <- lid; row$layer <- m$layer; row$pair <- m$pair
  row$gene <- m$gene; row$ld_bin <- m$ld_bin; row$pp_orig_fullwin <- m$coloc_pp
  row$chrom <- m$chrom
  row$pos_a <- m$pos19_a; row$pos_b <- m$pos19_b
  row$r2_lead <- m$r2
  row$note <- ""

  if (!file.exists(ss_p) || !file.exists(raw_p)) {
    row$note <- "missing_input"
    fwrite(as.data.frame(row), res_file, sep = "\t", append = TRUE, col.names = FALSE)
    next
  }
  ok <- tryCatch({
    ss <- fread(ss_p, sep = "\t", data.table = FALSE)
    rw <- fread(raw_p, data.table = FALSE)
    nm <- grep("^[0-9]+:[0-9]+", names(rw), value = TRUE)
    if (length(nm) == 0) stop("no_snp_cols")
    vid  <- sub("_[^_]+$", "", nm)
    alle <- sub("^.*_", "", nm)
    G <- as.matrix(rw[, nm, drop = FALSE])
    G[G < 0] <- NA
    first <- !duplicated(vid)
    vid <- vid[first]; alle <- alle[first]; G <- G[, first, drop = FALSE]

    mi <- match(ss$snp, vid)
    okm <- !is.na(mi)
    ss <- ss[okm, ]
    G <- G[, mi[okm], drop = FALSE]
    alle <- alle[mi[okm]]
    s <- ifelse(alle == ss$alt, 1L, ifelse(alle == ss$ref, -1L, NA_integer_))
    bad <- is.na(s)
    if (any(bad)) {
      ss <- ss[!bad, ]; G <- G[, !bad, drop = FALSE]; s <- s[!bad]
    }

    ctr <- (m$pos19_a + m$pos19_b) / 2
    lo <- min(m$pos19_a, m$pos19_b) - WIN
    hi <- max(m$pos19_a, m$pos19_b) + WIN
    win <- ss$pos19 >= lo & ss$pos19 <= hi
    ss <- ss[win, ]; G <- G[, win, drop = FALSE]; s <- s[win]
    if (nrow(ss) > MAXSNP) {
      o <- order(abs(ss$pos19 - ctr))[1:MAXSNP]
      ss <- ss[o, ]; G <- G[, o, drop = FALSE]; s <- s[o]
    }
    row$n_snp_win <- length(win); row$n_snp_used <- nrow(ss)
    if (nrow(ss) < 50) { row$note <- "too_few_snp"; stop("too_few_snp") }

    okc <- apply(G, 2, function(x) {
      sum(!is.na(x)) > 0.9 * length(x) && isTRUE(var(x, na.rm = TRUE) > 0)
    })
    if (any(!okc)) {
      ss <- ss[okc, ]; G <- G[, okc, drop = FALSE]; s <- s[okc]
    }
    if (nrow(ss) < 50) { row$note <- "too_few_snp_valid"; stop("too_few_snp_valid") }

    LD <- cor(G, use = "pairwise.complete.obs")
    LD <- LD * outer(s, s)
    LD[is.na(LD)] <- 0; diag(LD) <- 1
    colnames(LD) <- rownames(LD) <- ss$snp

    mk <- function(b, se, n, maf)
      list(snp = ss$snp, beta = b, varbeta = se^2, N = n, type = "quant",
           MAF = pmin(maf, 1 - maf), LD = LD)
    d1 <- mk(ss$beta_t, ss$se_t, ss$N_t[1], ss$maf_t)
    d2 <- mk(ss$beta_b, ss$se_b, ss$N_b[1], ss$maf_b)

    ab <- coloc.abf(d1, d2)
    sm <- ab$summary
    row$abf_win_H3 <- as.numeric(sm["PP.H3.abf"])
    row$abf_win_H4 <- as.numeric(sm["PP.H4.abf"])
    row$abf_win_nsnps <- as.numeric(sm["nsnps"])
    mv <- c(sm["PP.H4.abf"], sm["PP.H3.abf"], sm["PP.H2.abf"],
            sm["PP.H1.abf"], sm["PP.H0.abf"])
    row$abf_win_main <- c("H4", "H3", "H2", "H1", "H0")[which.max(mv)]

    e1 <- ""; e2 <- ""
    r1 <- tryCatch(runsusie(d1, maxit = 300, repeat_until_convergence = FALSE),
                   error = function(e) { e1 <<- conditionMessage(e); NULL })
    r2 <- tryCatch(runsusie(d2, maxit = 300, repeat_until_convergence = FALSE),
                   error = function(e) { e2 <<- conditionMessage(e); NULL })
    if (is.null(r1) || is.null(r2)) {
      row$note <- paste0("runsusie_fail[", substr(e1, 1, 45), "|", substr(e2, 1, 45), "]")
      stop("rs_fail")
    }
    cs <- tryCatch(coloc.susie(r1, r2), error = function(e) NULL)
    if (is.null(cs) || is.null(cs$summary) || nrow(cs$summary) == 0) {
      row$note <- "no_cs_pair"
      stop("no_cs_pair")
    }
    sdf <- as.data.frame(cs$summary)
    row$n_cs_pairs <- nrow(sdf)
    row$n_cs1 <- length(unique(sdf$idx1))
    row$n_cs2 <- length(unique(sdf$idx2))
    h4 <- sdf$PP.H4.abf; h3 <- sdf$PP.H3.abf
    hi <- which(h4 >= 0.8)
    row$h4_gt08_pairs <- length(hi)
    row$h4_gt08_samesnp <- if (length(hi)) sum(sdf$hit1[hi] == sdf$hit2[hi]) else 0L
    pur <- function(fit, idx) {
      out <- rep(NA_real_, length(idx))
      tryCatch({
        st <- fit$sets
        if (!is.null(st$purity) && !is.null(st$cs_index)) {
          pr <- st$purity; ci <- st$cs_index
          for (k in seq_along(idx)) {
            j <- match(idx[k], ci)
            if (!is.na(j) && j <= nrow(pr)) out[k] <- as.numeric(pr[j, 1])
          }
        }
      }, error = function(e) NULL)
      out
    }
    p1 <- pur(r1, sdf$idx1); p2 <- pur(r2, sdf$idx2)
    mx <- function(v) if (length(v) && any(is.finite(v))) max(v, na.rm = TRUE) else NA_real_
    row$cs1_max_purity <- mx(p1)
    row$cs2_max_purity <- mx(p2)
    row$susie_max_H4 <- max(h4); row$susie_max_H3 <- max(h3)
    row$susie_max_pair <- sdf$idx1[which.max(h4)]
    row$susie_main <- if (max(h4) >= 0.8) "H4" else if (max(h3) >= 0.8) "H3" else "ambig"
    row$call_change <- paste0(m$coloc_pp, "->", row$susie_main)
    "ok"
  }, error = function(e) {
    if (is.na(row$note) || row$note == "") row$note <- paste0("err:", conditionMessage(e))
    "err"
  })

  fwrite(as.data.frame(row), res_file, sep = "\t", append = TRUE, col.names = FALSE)
  if (i %% 20 == 0 || i == nrow(loci)) {
    el <- as.numeric(difftime(Sys.time(), t00, units = "mins"))
    cat(sprintf("  ... %d/%d  %.1f min  最近: %s %s(%s) susie=%s\n",
                i, nrow(loci), el, lid, row$abf_win_main,
                ifelse(is.na(row$susie_max_H4), "-",
                       sprintf("H4=%.2f", row$susie_max_H4)), row$susie_main))
  }
}
cat(sprintf("[done] %d loci -> %s\n", nrow(loci), res_file))
