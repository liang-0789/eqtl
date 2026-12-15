# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import os, sys
import numpy as np
from scipy.stats import mannwhitneyu, spearmanr

sys.stdout.reconfigure(encoding="utf-8")
RES = _paths.RES
ORGAN = sys.argv[1] if len(sys.argv) > 1 else "colon"
SRC = os.path.join(RES, f"step3_{ORGAN}_mr.tsv")

tpm, disc, qd = [], [], []
with open(SRC, encoding="utf-8") as f:
    h = f.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(h)}
    for line in f:
        fl = line.rstrip("\n").split("\t")
        if len(fl) <= ix["q_diff"]: continue
        try:
            t = float(fl[ix["tpm"]])
        except Exception:
            continue
        d = fl[ix["sign_disc"]].strip().lower() in ("true", "1", "yes")
        tpm.append(t); disc.append(d)
        try: qd.append(float(fl[ix["q_diff"]]))
        except Exception: qd.append(1.0)

tpm = np.array(tpm); disc = np.array(disc); qd = np.array(qd)
n = len(tpm)
print(f"===== {ORGAN} · tpm vs discordance =====")
print(f"genes = {n:,}   discordant = {disc.sum():,} ({100*disc.mean():.1f}%)")

dt = tpm[disc]; ct = tpm[~disc]
print(f"\nmedian_tpm  discordant : median={np.median(dt):.3f}  mean={dt.mean():.3f}")
print(f"median_tpm  concordant : median={np.median(ct):.3f}  mean={ct.mean():.3f}")
p = mannwhitneyu(dt, ct, alternative="less").pvalue
print(f"MWU (disc tpm < conc tpm) p = {p:.3e}")

rho, prho = spearmanr(tpm, disc.astype(float))
print(f"Spearman(tpm, discordant) rho = {rho:+.4f}  p = {prho:.3e}")

print(f"\n{'tpm_quartile':<14}{'n':>7}{'disc_rate':>11}{'median_tpm':>12}")
qs = np.quantile(tpm, [0, .25, .5, .75, 1.0])
for i in range(4):
    m = (tpm >= qs[i]) & (tpm <= qs[i + 1] if i == 3 else tpm < qs[i + 1])
    if m.sum() == 0: continue
    print(f"Q{i+1:<13}{m.sum():>7}{100*disc[m].mean():>10.1f}%{np.median(tpm[m]):>12.3f}")

strict = disc & (qd < 0.05)
if strict.sum() > 3:
    print(f"\nstrict discordant (q<0.05) = {strict.sum()}")
    print(f"  their median_tpm median = {np.median(tpm[strict]):.3f}")
    print(f"  all genes median_tpm    = {np.median(tpm):.3f}")
