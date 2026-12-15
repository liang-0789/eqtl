# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import os, sys, csv, random
from collections import defaultdict

sys.stdout.reconfigure(encoding="utf-8")
RES = _paths.RES
ORGANS = ["kidney", "colon", "esophagus", "atrium"]
K_RAND = 5
N_PERM = 2000

def main():
    out = []
    for o in ORGANS:
        p = os.path.join(RES, "coloc_input", f"{o}_coloc_input.tsv")
        if not os.path.exists(p):
            print(f"[skip] {o}")
            continue
        bg = defaultdict(list)
        with open(p, encoding="utf-8-sig") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                try:
                    bb, bt = float(r["beta_b"]), float(r["beta_t"])
                except Exception:
                    continue
                if bb == 0 or bt == 0:
                    continue
                bg[r["gene"]].append((bb, bt))

        rng = random.Random(42)
        lead_disc = 0
        rand_disc = rand_n = 0
        lead_pairs = []
        for g, v in bg.items():
            if len(v) < 5:
                continue
            li = max(range(len(v)), key=lambda k: abs(v[k][1]))
            bb, bt = v[li]
            lead_pairs.append((bb, bt))
            if bb * bt < 0:
                lead_disc += 1
            others = [k for k in range(len(v)) if k != li]
            for k in rng.sample(others, min(K_RAND, len(others))):
                rand_n += 1
                if v[k][0] * v[k][1] < 0:
                    rand_disc += 1

        n = len(lead_pairs)
        c2_lead = lead_disc / n if n else float("nan")
        c2_rand = rand_disc / rand_n if rand_n else float("nan")

        bs = [x[0] for x in lead_pairs]
        tss = [x[1] for x in lead_pairs]
        null = []
        for _ in range(N_PERM):
            rng.shuffle(bs)
            d = sum(1 for a, b in zip(bs, tss) if a * b < 0)
            null.append(d / n)
        null_mu = sum(null) / len(null)
        null_sd = (sum((x - null_mu) ** 2 for x in null) / len(null)) ** 0.5

        print(f"[{o}] n={n}  C2lead={100*c2_lead:.2f}%  C2rand={100*c2_rand:.2f}%  "
              f"C3null={100*null_mu:.2f}%±{100*null_sd:.2f}%")
        out.append((o, n, c2_lead, c2_rand, null_mu, null_sd))

    po = os.path.join(RES, "mr_benchmark_controls.tsv")
    with open(po, "w", encoding="utf-8") as fo:
        fo.write("organ\tn_genes\tdisc_at_lead\tdisc_at_random_variant\tperm_null_mean\tperm_null_sd\n")
        for r in out:
            fo.write(f"{r[0]}\t{r[1]}\t{r[2]:.6g}\t{r[3]:.6g}\t{r[4]:.6g}\t{r[5]:.6g}\n")
        if out:
            n = sum(r[1] for r in out)
            fo.write(f"POOLED\t{n}\t{sum(r[2]*r[1] for r in out)/n:.6g}\t"
                     f"{sum(r[3] for r in out)/len(out):.6g}\t"
                     f"{sum(r[4] for r in out)/len(out):.6g}\t"
                     f"{sum(r[5] for r in out)/len(out):.6g}\n")
    print(f"[saved] {po}")

if __name__ == "__main__":
    main()
