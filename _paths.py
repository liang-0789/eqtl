# -*- coding: utf-8 -*-
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_Parent = os.path.dirname(_HERE)
BASE = os.environ.get("FIBROQTL_BASE") or (_Parent if os.path.basename(_HERE).lower() == "scripts" else _HERE)
RES = os.environ.get("FIBROQTL_RES") or os.path.join(BASE, "results")
DATA = os.environ.get("FIBROQTL_DATA") or os.path.join(BASE, "data")
FIG_MAIN = os.environ.get("FIBROQTL_FIGMAIN") or os.path.join(BASE, "figures", "main")
FIG_SUPP = os.environ.get("FIBROQTL_FIGSUPP") or os.path.join(BASE, "figures", "supp")
REF = os.environ.get("FIBROQTL_REF") or os.path.join(BASE, "ref")
DKD = os.environ.get("FIBROQTL_DKD") or os.path.join(BASE, "dkd")
DKD_ROOT = os.path.dirname(DKD)
PY = os.environ.get("FIBROQTL_PY") or sys.executable
R = os.environ.get("FIBROQTL_R") or "Rscript"


def require(path, what):
    if not path or not os.path.exists(path):
        raise SystemExit("missing %s: %s" % (what, path))
    return path
