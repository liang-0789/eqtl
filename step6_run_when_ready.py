# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import os, sys, glob, time, subprocess, datetime

from _paths import PY, R, require      # noqa: E402  (解释器路径集中管理, A11)

BASE = _paths.BASE
RSCRIPT = R
BLOOD_EXPECT = 1641118096
LOG = os.path.join(BASE, "results", "coloc_run.log")

ORGANS = [
    ("kidney",    "QTD000261.cc.parquet", "step3_kidney_mr.tsv"),
    ("colon",     "QTD000226.cc.parquet", "step3_colon_mr.tsv"),
    ("esophagus", "QTD000241.cc.parquet", "step3_esophagus_mr.tsv"),
    ("atrium",    "QTD000251.cc.parquet", "step3_atrium_mr.tsv"),
]

def log(msg):
    line = f"[{datetime.datetime.now():%Y-%m-%d %H:%M:%S}] {msg}"
    print(line, flush=True)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(line + "\n")

def find_ready_blood():
    cands = glob.glob(os.path.join(BASE, "data", "QTD000356*.parquet"))
    cands = [c for c in cands if not c.endswith(".tmp")]
    for c in cands:
        try:
            if os.path.getsize(c) != BLOOD_EXPECT:
                continue
            import pyarrow.parquet as pq
            n = pq.ParquetFile(c).metadata.num_rows
            return c, n
        except Exception:
            continue
    return None, 0

def wait_for_blood():
    log("watcher start: waiting for GTEx v10 blood .cc (=%d bytes)" % BLOOD_EXPECT)
    while True:
        path, nrows = find_ready_blood()
        if path:
            log(f"blood ready: {path} rows={nrows:,}")
            return path
        time.sleep(120)

def run(cmd):
    log("RUN " + " ".join(cmd))
    r = subprocess.run(cmd, cwd=BASE, capture_output=True, text=True, encoding="utf-8")
    for s in (r.stdout or "").strip().splitlines():
        log("  | " + s)
    if r.returncode != 0:
        for s in (r.stderr or "").strip().splitlines()[-15:]:
            log("  ! " + s)
    return r.returncode

def main():
    require(PY, "Python 解释器")
    require(RSCRIPT, "Rscript 解释器")
    blood = wait_for_blood()
    ok = []
    for organ, tis, st3 in ORGANS:
        log(f"=== {organ} ===")
        rc1 = run([PY, os.path.join(BASE, "scripts", "step6_coloc_prep.py"),
                   "--organ", organ,
                   "--tissue-parquet", os.path.join(BASE, "data", tis),
                   "--blood-parquet", blood,
                   "--step3", os.path.join(BASE, "results", st3),
                   "--out", os.path.join(BASE, "results", "coloc_input"),
                   "--control-n", "auto"])
        if rc1 != 0:
            log(f"{organ}: prep FAILED rc={rc1}")
            continue
        rc2 = run([RSCRIPT, os.path.join(BASE, "scripts", "step6_coloc_run.R"),
                   os.path.join(BASE, "results", "coloc_input", f"{organ}_coloc_input.tsv"),
                   os.path.join(BASE, "results", "coloc_out", f"{organ}_coloc_blood.tsv")])
        if rc2 == 0:
            ok.append(organ)
        else:
            log(f"{organ}: coloc FAILED rc={rc2}")

    outp = os.path.join(BASE, "results", "coloc_out", "all_organs_coloc_blood.tsv")
    wrote = False
    with open(outp, "w", encoding="utf-8") as fo:
        for organ in ok:
            fp = os.path.join(BASE, "results", "coloc_out", f"{organ}_coloc_blood.tsv")
            if not os.path.exists(fp):
                continue
            with open(fp, encoding="utf-8") as fi:
                hdr = fi.readline()
                if not wrote:
                    fo.write("organ\t" + hdr)
                    wrote = True
                for line in fi:
                    fo.write(f"{organ}\t" + line)
    log(f"DONE organs_ok={ok} combined={outp}")

if __name__ == "__main__":
    main()
