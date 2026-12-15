# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import csv
import math
import numpy as np
from scipy import stats

sys.stdout.reconfigure(encoding="utf-8")
RES = _paths.RES
ORGANS = ["kidney", "colon", "esophagus", "atrium"]

def rd(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def gv(r, k):
    try:
        v = float(r[k])
        return v if math.isfinite(v) else None
    except Exception:
        return None

def load_signs():
    
    bt, bd, zt, zb = {}, {}, {}, {}
    for o in ORGANS:
        for r in rd(os.path.join(RES, f"step3_{o}_mr.tsv")):
            k = (o, r["ensg"])
            bt[k] = gv(r, "b_tissue")
            zt[k] = gv(r, "z_tissue")
            zb[k] = gv(r, "z_blood")
            bd[k] = str(r.get("sign_disc", "")).strip().lower() in ("true", "1", "yes")
    return bt, bd, zt, zb

def binof(r2):
    return "<0.1" if r2 < 0.1 else ("0.1-0.5" if r2 < 0.5 else ">=0.5")

def empirical(bt, bd, zt, zb, zmin):
    rows = rd(os.path.join(RES, "lead_ld_pairs.tsv"))
    agg = {}
    skipped = 0
    for r in rows:
        r2 = gv(r, "r2")
        if r2 is None:
            skipped += 1
            continue
        layer = r["layer"]
        a, b = r["pair"].split("_vs_")
        g = r["gene"]
        if layer in ("blood-tissue(rand)", "blood-tissue(enriched)"):
            o = b
            if o not in ORGANS or (o, g) not in bd:
                skipped += 1
                continue
            if zmin > 0:
                zv = [zb[(o, g)], zt[(o, g)]]
                if any(v is None or v < zmin for v in zv):
                    skipped += 1
                    continue
            disc = bd[(o, g)]
        else:
            if (a, g) not in bt or (b, g) not in bt:
                skipped += 1
                continue
            va, vb = bt[(a, g)], bt[(b, g)]
            if va is None or vb is None:
                skipped += 1
                continue
            if zmin > 0:
                zv = [zb[(a, g)], zt[(a, g)], zb[(b, g)], zt[(b, g)]]
                if any(v is None or v < zmin for v in zv):
                    skipped += 1
                    continue
            disc = (va * vb) < 0
        k = (layer, binof(r2))
        s = agg.setdefault(k, [0, 0])
        s[0] += 1
        s[1] += 1 if disc else 0
    print(f"[empirical zmin={zmin}] matched={sum(v[0] for v in agg.values()):,} skipped={skipped:,}")
    out = []
    for layer in ["organ-organ", "blood-tissue(rand)", "blood-tissue(enriched)"]:
        lo = agg.get((layer, "<0.1"), [0, 0])
        hi = agg.get((layer, ">=0.5"), [0, 0])
        p = None
        if lo[0] and hi[0]:
            p = stats.fisher_exact([[lo[1], lo[0] - lo[1]], [hi[1], hi[0] - hi[1]]])[1]
        for bn in ["<0.1", "0.1-0.5", ">=0.5", "ALL"]:
            if bn == "ALL":
                n = sum(agg.get((layer, x), [0, 0])[0] for x in ["<0.1", "0.1-0.5", ">=0.5"])
                d = sum(agg.get((layer, x), [0, 0])[1] for x in ["<0.1", "0.1-0.5", ">=0.5"])
            else:
                n, d = agg.get((layer, bn), [0, 0])
            if not n:
                continue
            out.append([layer, zmin, bn, n, d, f"{100*d/n:.2f}",
                        "" if bn != "<0.1" or p is None else f"{p:.3g}"])
            print(f"  {layer:24} |z|>={zmin:<3} {bn:8} n={n:>5} disc={d:>4} rate={100*d/n:5.2f}%")
    return out

def sim(rng, n_rep, n_blood, n_tissue, r, z_tissue_target=10.0):
    
    b = z_tissue_target / math.sqrt(n_tissue)
    lam_b = math.sqrt(n_blood) * b
    lam_t = math.sqrt(n_tissue) * b
    cov = np.array([[1.0, abs(r)], [abs(r), 1.0]])
    mb = np.array([lam_b, lam_b * r])
    mt = np.array([lam_t, lam_t * r])
    z1 = rng.multivariate_normal(mb, cov, size=n_rep)
    z2 = rng.multivariate_normal(mt, cov, size=n_rep)
    lead1 = np.abs(z1).argmax(1)
    lead2 = np.abs(z2).argmax(1)
    s1 = np.sign(z1[np.arange(n_rep), lead1])
    s2 = np.sign(z2[np.arange(n_rep), lead2])
    switch = lead1 != lead2
    disc = s1 != s2
    out = {}
    for zmin in (0.0, 10.0):
        keep = (np.abs(s1) > 0) & (np.abs(s2) > 0)
        keep &= (np.abs(z1[np.arange(n_rep), lead1]) >= zmin) & \
                (np.abs(z2[np.arange(n_rep), lead2]) >= zmin)
        nk = int(keep.sum())
        sw = switch[keep]
        dc = disc[keep]
        out[zmin] = dict(
            n_kept=nk,
            p_switch=float(sw.mean()) if nk else float("nan"),
            p_disc=float(dc.mean()) if nk else float("nan"),
            dsw=int(dc[sw].sum()), nsw=int(sw.sum()),
            dsm=int(dc[~sw].sum()), nsm=int((~sw).sum()),
        )
    return out

def simulation():
    rng = np.random.default_rng(20261022)
    n_rep = 200000
    out = []
    hdr = (f"{'N_blood':>8} {'N_tissue':>9} {'r':>6} {'zmin':>5} {'n_kept':>8} "
           f"{'switch%':>8} {'disc%':>7} {'disc|switch%':>12} {'disc|same%':>10}")
    print(hdr)
    for n2 in [103, 418, 459, 614]:
        for r in [0.5, 0.8, 0.9, 0.99]:
            res = sim(rng, n_rep, 31684, n2, r)
            for zmin in (0.0, 10.0):
                s = res[zmin]
                ds = 100 * s["dsw"] / max(s["nsw"], 1)
                dm = 100 * s["dsm"] / max(s["nsm"], 1)
                out.append([31684, n2, f"{r:g}", f"{zmin:g}", s["n_kept"], n_rep,
                            f"{100*s['p_switch']:.2f}", f"{100*s['p_disc']:.2f}",
                            f"{ds:.2f}", f"{dm:.2f}"])
                print(f"{31684:>8} {n2:>9} {r:>6.2f} {zmin:>5.0f} {s['n_kept']:>8,} "
                      f"{100*s['p_switch']:>8.2f} {100*s['p_disc']:>7.2f} {ds:>12.2f} {dm:>10.2f}")
    for n2 in [103, 614]:
        res = sim(rng, n_rep, 31684, n2, -0.9)
        for zmin in (0.0, 10.0):
            s = res[zmin]
            ds = 100 * s["dsw"] / max(s["nsw"], 1)
            dm = 100 * s["dsm"] / max(s["nsm"], 1)
            out.append([31684, n2, "-0.9", f"{zmin:g}", s["n_kept"], n_rep,
                        f"{100*s['p_switch']:.2f}", f"{100*s['p_disc']:.2f}",
                        f"{ds:.2f}", f"{dm:.2f}"])
            print(f"{31684:>8} {n2:>9} {-0.9:>6.2f} {zmin:>5.0f} {s['n_kept']:>8,} "
                  f"{100*s['p_switch']:>8.2f} {100*s['p_disc']:>7.2f} {ds:>12.2f} {dm:>10.2f}")
    res = sim(rng, n_rep, 31684, 31684, 0.9)
    for zmin in (0.0, 10.0):
        s = res[zmin]
        out.append([31684, 31684, "0.9", f"{zmin:g}", s["n_kept"], n_rep,
                    f"{100*s['p_switch']:.2f}", f"{100*s['p_disc']:.2f}",
                    f"{100*s['dsw']/max(s['nsw'],1):.2f}",
                    f"{100*s['dsm']/max(s['nsm'],1):.2f}"])
        print(f"{31684:>8} {31684:>9} {0.9:>6.2f} {zmin:>5.0f} {s['n_kept']:>8,} "
              f"{100*s['p_switch']:>8.2f} {100*s['p_disc']:>7.2f} "
              f"{100*s['dsw']/max(s['nsw'],1):>12.2f} {100*s['dsm']/max(s['nsm'],1):>10.2f}")
    po = os.path.join(RES, "power_lead_switch_sim.tsv")
    with open(po, "w", encoding="utf-8") as fo:
        fo.write("n_blood\tn_tissue\tr\tmin_abs_z\tn_kept\tn_rep\tswitch_pct\t"
                 "discordance_pct\tdiscordance_given_switch_pct\tdiscordance_given_same_pct\n")
        for r in out:
            fo.write("\t".join(str(x) for x in r) + "\n")
    print(f"[saved] {po}")

if __name__ == "__main__":
    bt, bd, zt, zb = load_signs()
    rows = []
    for zmin in (0.0, 10.0):
        rows += empirical(bt, bd, zt, zb, zmin)
    po = os.path.join(RES, "ld_resolved_discordance.tsv")
    with open(po, "w", encoding="utf-8") as fo:
        fo.write("layer\tmin_abs_z\tld_bin\tn\tn_disc\tdisc_rate_pct\tp_low_vs_high_fisher\n")
        for r in rows:
            fo.write("\t".join(str(x) for x in r) + "\n")
    print(f"[saved] {po}\n")
    simulation()
