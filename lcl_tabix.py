# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import struct
import urllib.request
import zlib

BASE = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000221/"
GZ = BASE + "QTD000221.all.tsv.gz"
TBI = BASE + "QTD000221.all.tsv.gz.tbi"
CACHE = os.path.join(_paths.DATA, "_lcl_cache")

def http_range(url, s, e, timeout=90):
    req = urllib.request.Request(url, headers={"Range": f"bytes={s}-{e}"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()

def gunzip_all(path):
    raw = open(path, "rb").read()
    out = bytearray()
    i = 0
    while i < len(raw):
        bsize = struct.unpack("<H", raw[i + 16:i + 18])[0] + 1
        cdata = raw[i + 18:i + bsize - 8]
        out += zlib.decompress(cdata, -15)
        i += bsize
    return bytes(out)

def fetch_tbi():
    os.makedirs(CACHE, exist_ok=True)
    p = os.path.join(CACHE, "QTD000221.all.tsv.gz.tbi")
    if not os.path.exists(p):
        print("downloading .tbi ...", flush=True)
        open(p, "wb").write(http_range(TBI, 0, 10**9))
    return p

def parse_tbi(p):
    d = gunzip_all(p)
    assert d[:4] == b"TBI\x01", d[:4]
    i = 4
    n_ref, fmt, col_seq, col_beg, col_end, meta, skip, l_nm = struct.unpack("<8i", d[i:i + 32])
    i += 32
    names = d[i:i + l_nm].decode().rstrip("\x00").split("\x00") if l_nm else []
    i += l_nm
    idx = {}
    for r in range(n_ref):
        n_bin = struct.unpack("<i", d[i:i + 4])[0]; i += 4
        bins = {}
        for _ in range(n_bin):
            bin_id, n_chunk = struct.unpack("<Ii", d[i:i + 8]); i += 8
            chunks = [struct.unpack("<QQ", d[i + k * 16:i + k * 16 + 16]) for k in range(n_chunk)]
            i += n_chunk * 16
            bins[bin_id] = chunks
        n_intv = struct.unpack("<i", d[i:i + 4])[0]; i += 4
        intv = [struct.unpack("<Q", d[i + k * 8:i + k * 8 + 8])[0] for k in range(n_intv)]
        i += n_intv * 8
        idx[names[r] if r < len(names) else str(r)] = (bins, intv)
    return dict(fmt=fmt, col_seq=col_seq, col_beg=col_beg, col_end=col_end,
                meta=meta, skip=skip, names=names, idx=idx)

def reg2bins(beg, end):
    end -= 1
    bins = [0]
    for shift, off in ((26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)):
        b = off + (beg >> shift)
        e = off + (end >> shift)
        bins += list(range(b, e + 1))
    return bins

class BGZFReader:
    def __init__(self, url, chunk=65536):
        self.url = url
        self.chunk = chunk
        self.base = 0
        self.data = b""
        self.bytes_fetched = 0

    def _ensure(self, end_abs):
        while self.base + len(self.data) < end_abs:
            s = self.base + len(self.data)
            e = max(s + self.chunk - 1, end_abs - 1)
            d = http_range(self.url, s, e)
            self.bytes_fetched += len(d)
            self.data += d

    def iter_lines(self, vstart, vend):
        start_block = vstart >> 16
        within = vstart & 0xFFFF
        self.base = start_block
        self.data = b""
        abs_off = start_block
        pending = b""
        while True:
            self._ensure(abs_off + 32)
            bsize = struct.unpack("<H", self.data[abs_off - self.base + 16:abs_off - self.base + 18])[0] + 1
            self._ensure(abs_off + bsize)
            j = abs_off - self.base
            cdata = self.data[j + 18:j + bsize - 8]
            raw = zlib.decompress(cdata, -15)
            if within:
                raw = raw[within:]
                within = 0
            buf = pending + raw
            lines = buf.split(b"\n")
            pending = lines.pop()
            for ln in lines:
                yield ln.decode()
            abs_off += bsize
            if abs_off << 16 > vend and bsize > 0:
                if abs_off >= (vend >> 16):
                    if pending:
                        yield pending.decode()
                    return

def query(chrom, beg, end):
    ix = parse_tbi(fetch_tbi())
    if chrom not in ix["idx"]:
        raise SystemExit(f"chrom {chrom} not in index: {ix['names'][:5]}...")
    bins, intv = ix["idx"][chrom]
    lo = intv[beg >> 14] if (beg >> 14) < len(intv) else 0
    min_off = max(lo, 0)
    chunks = []
    for b in reg2bins(beg, end):
        for cbeg, cend in bins.get(b, []):
            if cend > min_off:
                chunks.append((max(cbeg, min_off), cend))
    chunks.sort()
    merged = []
    for c in chunks:
        if merged and c[0] <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], c[1]))
        else:
            merged.append(list(c))
    out = []
    rd = BGZFReader(GZ)
    for cbeg, cend in merged:
        for ln in rd.iter_lines(cbeg, cend):
            fl = ln.split("\t")
            if len(fl) <= ix["col_beg"]:
                continue
            try:
                p = int(fl[ix["col_beg"] - 1])
            except Exception:
                continue
            if beg <= p < end:
                out.append(fl)
    return out, ix, rd.bytes_fetched

def show_head(n=3):
    data = http_range(GZ, 0, 70000)
    out = []
    i = 0
    while i < len(data) and len(out) < n:
        bsize = struct.unpack("<H", data[i + 16:i + 18])[0] + 1
        raw = zlib.decompress(data[i + 18:i + bsize - 8], -15)
        out += raw.decode(errors="replace").split("\n")
        i += bsize
    for k, ln in enumerate(out[:n + 1]):
        print(f"[{k}] {ln}")

if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "head"
    if cmd == "head":
        show_head()
    elif cmd == "q":
        chrom, reg = sys.argv[2], sys.argv[3]
        beg, end = [int(x) for x in reg.split("-")]
        rows, ix, nb = query(chrom, beg, end)
        print(f"format={ix['fmt']} col_seq={ix['col_seq']} names={ix['names']}")
        print(f"rows={len(rows)}  bytes_fetched={nb:,}")
        for r in rows[:8]:
            print("\t".join(r))
    else:
        sys.exit("unknown cmd")
