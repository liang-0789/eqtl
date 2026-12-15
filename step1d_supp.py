# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import sys, os
sys.stdout.reconfigure(encoding="utf-8")
RES = _paths.RES

MARKERS = {
    "PODO": ["NPHS1","NPHS2","PODXL","WT1","SYNPO"],
    "PT": ["SLC34A1","LRP2","CUBN","SLC22A6","SLC22A8","ALDOB","GATM"],
    "TAL": ["SLC12A1","UMOD","KCNJ1","CASR"],
    "DCT": ["SLC12A3","CALB1","PVALB","TRPM6"],
    "CD_PC": ["AQP2","AVPR2","SCNN1G","HSD11B2"],
    "CD_IC": ["ATP6V1G3","ATP6V0D2","SLC4A1","SLC26A4"],
    "ENDO": ["PECAM1","CDH5","VWF","EMCN","FLT1"],
    "MES_SMC": ["PDGFRB","ACTA2","MYH11","RGS5","TAGLN"],
    "FIB": ["PDGFRA","COL1A1","COL1A2","DCN","LUM"],
    "IMMUNE": ["PTPRC","CD3E","CD3D","MS4A1","CD68","LYZ","NKG7","IL7R"],
}
allmk = {g for v in MARKERS.values() for g in v}

disc_all, disc26 = [], []
with open(os.path.join(RES, "step1_calibration.tsv"), encoding="utf-8") as f:
    hdr = f.readline().rstrip("\n").split("\t"); ix = {c:i for i,c in enumerate(hdr)}
    for line in f:
        fl = line.rstrip("\n").split("\t")
        if len(fl) <= ix["q_diff"]: continue
        g = fl[ix["gene"]].strip().upper()
        if not g: continue
        if fl[ix["sign_discordant"]].strip().lower() in ("true","1","yes"):
            disc_all.append((g, float(fl[ix["z_diff"]]), float(fl[ix["q_diff"]])))
            try:
                if float(fl[ix["q_diff"]]) < 0.05: disc26.append(g)
            except Exception: pass

print(f"discordant total = {len(disc_all)}")
print(f"\n=== 26 strict discordant genes ===")
for g, z, q in sorted(disc_all, key=lambda x: x[2]):
    if q < 0.05: print(f"   {g:<12} z_diff={z:>7.2f}  q={q:.2e}")

ov_all = sorted({g for g,_,_ in disc_all} & allmk)
ov26 = sorted(set(disc26) & allmk)
print(f"\nmarker overlap in 314: {len(ov_all)} -> {ov_all}")
print(f"marker overlap in 26 : {len(ov26)} -> {ov26}")

N = 2789; n314 = len(disc_all); K = len(allmk)
print(f"\nexpected overlap in 314 (hypergeom) = {n314*K/N:.2f}  (observed {len(ov_all)})")
