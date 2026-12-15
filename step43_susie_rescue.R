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
RES  <- Sys.getenv("FIBROQTL_RES", unset = file.path(.project_root(), "results"))

args <- commandArgs(trailingOnly = TRUE)
getarg <- function(k, d) {
  h <- grep(paste0("^--", k, "="), args, value = TRUE)
  if (length(h)) sub(paste0("^--", k, "="), "", h[1]) else d
}
loci_sel <- getarg("loci", "ALL")
MAXSNP   <- as.integer(getarg("maxsnp", "400"))
TOL      <- as.numeric(getarg("tol", "1e-3"))
SHARD    <- getarg("shard", "1/1")
OUTF     <- getarg("out", file.path(WORK, "out_rescue", "rescue_results.tsv"))
dir.create(dirname(OUTF), showWarnings = FALSE, recursive = TRUE)

loci <- fread(file.path(WORK, "loci.tsv"), sep = "\t", data.table = FALSE)
lead <- fread(file.path(RES, "lead_ld_pairs.tsv"), sep = "\t", data.table = FALSE)
lead <- lead[, c("layer", "pair", "gene", "pos19_a", "pos19_b")]
loci <- merge(loci, lead, by = c("layer", "pair", "gene"), all.x = TRUE)
if (loci_sel != "ALL") loci <- loci[loci$locus_id %in% strsplit(loci_sel, ",")[[1]], ]
sp <- as.integer(strsplit(SHARD, "/")[[1]])
if (sp[2] > 1) loci <- loci[seq(sp[1], nrow(loci), by = sp[2]), ]

COLS <- c("locus_id", "layer", "pair", "gene", "ld_bin", "pp_orig_fullwin",
          "n_snp_win", "n_snp_used", "ld_rank", "ld_min_eig_ratio",
          "abf_win_H3", "abf_win_H4", "abf_win_main",
          "n_cs_pairs", "susie_max_H3", "susie_max_H4", "susie_main", "note")
if (!file.exists(OUTF)) writeLines(paste(COLS, collapse = "\t"), OUTF)
cat(sprintf("[input] loci=%d maxsnp=%d tol=%g shard=%s\n", nrow(loci), MAXSNP, TOL, SHARD))

regularize <- function(LD, tol) {
  e <- eigen(LD, symmetric = TRUE)
  ev <- e$values
  fl <- max(ev) * tol
  ev2 <- pmax(ev, fl)
  L2 <- e$vectors %*% (ev2 * t(e$vectors))
  d <- sqrt(diag(L2))
  L2 <- L2 / outer(d, d)
  diag(L2) <- 1
  list(LD = L2, rank = sum(ev > fl), min_ratio = min(ev) / max(ev))
}

t0 <- Sys.time()
for (i in seq_len(nrow(loci))) {
  m <- loci[i, ]
  lid <- m$locus_id
  row <- as.list(rep(NA, length(COLS))); names(row) <- COLS
  row$locus_id <- lid; row$layer <- m$layer; row$pair <- m$pair; row$gene <- m$gene
  row$ld_bin <- m$ld_bin; row$pp_orig_fullwin <- m$coloc_pp; row$note <- NA_character_

  ss_p  <- file.path(WORK, "ss", paste0(lid, ".tsv"))
  raw_p <- file.path(WORK, "geno", paste0(lid, ".raw"))
  if (!file.exists(ss_p) || !file.exists(raw_p)) {
    row$note <- "missing_input"
    fwrite(as.data.frame(row), OUTF, sep = "\t", append = TRUE, col.names = FALSE)
    next
  }
  tryCatch({
    ss <- fread(ss_p, sep = "\t", data.table = FALSE)
    rw <- fread(raw_p, data.table = FALSE)
    nm <- grep("^[0-9]+:[0-9]+", names(rw), value = TRUE)
    if (length(nm) == 0) stop("no_snp_cols")
    vid  <- sub("_[^_]+$", "", nm)
    alle <- sub("^.*_", "", nm)
    G <- as.matrix(rw[, nm, drop = FALSE]); G[G < 0] <- NA
    first <- !duplicated(vid)
    vid <- vid[first]; alle <- alle[first]; G <- G[, first, drop = FALSE]

    mi <- match(ss$snp, vid); okm <- !is.na(mi)
    ss <- ss[okm, ]; G <- G[, mi[okm], drop = FALSE]; alle <- alle[mi[okm]]
    s <- ifelse(alle == ss$alt, 1L, ifelse(alle == ss$ref, -1L, NA_integer_))
    bad <- is.na(s)
    if (any(bad)) { ss <- ss[!bad, ]; G <- G[, !bad, drop = FALSE]; s <- s[!bad] }

    ctr <- (m$pos19_a + m$pos19_b) / 2
    lo <- min(m$pos19_a, m$pos19_b) - 100000
    hi <- max(m$pos19_a, m$pos19_b) + 100000
    win <- ss$pos19 >= lo & ss$pos19 <= hi
    ss <- ss[win, ]; G <- G[, win, drop = FALSE]; s <- s[win]
    row$n_snp_win <- sum(win)
    if (nrow(ss) > MAXSNP) {
      o <- order(abs(ss$pos19 - ctr))[1:MAXSNP]
      ss <- ss[o, ]; G <- G[, o, drop = FALSE]; s <- s[o]
    }
    row$n_snp_used <- nrow(ss)
    if (nrow(ss) < 50) { row$note <- "too_few_snp"; stop("too_few_snp") }

    okc <- apply(G, 2, function(x) {
      sum(!is.na(x)) > 0.9 * length(x) && isTRUE(var(x, na.rm = TRUE) > 0)
    })
    if (any(!okc)) { ss <- ss[okc, ]; G <- G[, okc, drop = FALSE]; s <- s[okc] }
    row$n_snp_used <- nrow(ss)
    if (nrow(ss) < 50) { row$note <- "too_few_snp_valid"; stop("too_few_snp_valid") }

    LD <- cor(G, use = "pairwise.complete.obs")
    LD <- LD * outer(s, s)
    LD[is.na(LD)] <- 0; diag(LD) <- 1
    rg <- regularize(LD, TOL)
    LD <- rg$LD
    row$ld_rank <- rg$rank
    row$ld_min_eig_ratio <- signif(rg$min_ratio, 4)
    colnames(LD) <- rownames(LD) <- ss$snp

    mk <- function(b, se, n, maf)
      list(snp = ss$snp, beta = b, varbeta = se^2, N = n, type = "quant",
           MAF = pmin(maf, 1 - maf), LD = LD)
    d1 <- mk(ss$beta_t, ss$se_t, ss$N_t[1], ss$maf_t)
    d2 <- mk(ss$beta_b, ss$se_b, ss$N_b[1], ss$maf_b)

    ab <- coloc.abf(d1, d2); sm <- ab$summary
    row$abf_win_H3 <- as.numeric(sm["PP.H3.abf"]); row$abf_win_H4 <- as.numeric(sm["PP.H4.abf"])
    mv <- c(sm["PP.H4.abf"], sm["PP.H3.abf"], sm["PP.H2.abf"], sm["PP.H1.abf"], sm["PP.H0.abf"])
    row$abf_win_main <- c("H4", "H3", "H2", "H1", "H0")[which.max(mv)]

    e1 <- ""; e2 <- ""
    r1 <- tryCatch(runsusie(d1, maxit = 500, repeat_until_convergence = FALSE,
                            estimate_residual_variance = FALSE),
                   error = function(e) { e1 <<- conditionMessage(e); NULL })
    r2 <- tryCatch(runsusie(d2, maxit = 500, repeat_until_convergence = FALSE,
                            estimate_residual_variance = FALSE),
                   error = function(e) { e2 <<- conditionMessage(e); NULL })
    if (is.null(r1) || is.null(r2)) {
      row$note <- paste0("runsusie_fail[", substr(e1, 1, 40), "|", substr(e2, 1, 40), "]")
      stop("rs_fail")
    }
    cs <- tryCatch(coloc.susie(r1, r2), error = function(e) NULL)
    if (is.null(cs) || is.null(cs$summary) || nrow(cs$summary) == 0) {
      row$note <- "no_cs_pair"; stop("no_cs_pair")
    }
    sdf <- as.data.frame(cs$summary)
    row$n_cs_pairs <- nrow(sdf)
    h4 <- sdf$PP.H4.abf; h3 <- sdf$PP.H3.abf
    row$susie_max_H4 <- max(h4); row$susie_max_H3 <- max(h3)
    row$susie_main <- if (max(h4) >= 0.8) "H4" else if (max(h3) >= 0.8) "H3" else "ambig"
    "ok"
  }, error = function(e) {
    if (is.na(row$note) || row$note == "") row$note <- paste0("err:", conditionMessage(e))
    NULL
  })

  fwrite(as.data.frame(row), OUTF, sep = "\t", append = TRUE, col.names = FALSE)
  if (i %% 25 == 0 || i == nrow(loci)) {
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    cat(sprintf("  ... %d/%d %.1f min  recent %s %s\n", i, nrow(loci), el, lid,
                ifelse(is.na(row$susie_main), "-", row$susie_main)))
  }
}
cat(sprintf("[done] -> %s\n", OUTF))
