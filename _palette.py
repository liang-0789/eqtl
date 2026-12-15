# -*- coding: utf-8 -*-


__all__ = [
    "PAL", "ORGC", "ORGTXT", "C_SAME", "C_DIFF", "C_GRAY", "C_ACCENT",
    "ORGANS", "ORG_LABEL", "ORG_LABELS",
    "INK", "INK_SOFT", "INK_MUTED", "NEUTRAL", "RULE",
    "SIGNAL", "SIGNAL_DK", "WASH", "WASH_FILL", "WASH_EDGE",
    "RAMP_DARK", "RAMP_MID", "RAMP_LIGHT", "ACCENT",
]

PAL = {
    "ink":       "#272727",
    "ink_soft":  "#4D4D4D",
    "ink_muted": "#767676",
    "neutral":   "#CFCECE",
    "rule":      "#767676",
    "signal":    "#3775BA",
    "signal_dk": "#0F4D92",
    "wash":      "#C3D6EA",
    "wash_fill": "#EAF0F7",
    "wash_edge": "#A5C1E0",
    "accent":    "#B64342",
    "same":      "#3775BA",
    "diff":      "#B64342",
    "kidney":    "#17456F",
    "colon":     "#2F6BA8",
    "esophagus": "#6695BE",
    "atrium":    "#A9C4DD",
    "ramp_dark":  "#0F4D92",
    "ramp_mid":   "#6F94BE",
    "ramp_light": "#C3D6EA",
    "gray":     "#767676",
    "box_fill": "#F5F5F5",
    "box_edge": "#CFCECE",
}

INK, INK_SOFT, INK_MUTED, NEUTRAL, RULE = (
    PAL["ink"], PAL["ink_soft"], PAL["ink_muted"], PAL["neutral"], PAL["rule"])
SIGNAL, SIGNAL_DK = PAL["signal"], PAL["signal_dk"]
WASH, WASH_FILL, WASH_EDGE = PAL["wash"], PAL["wash_fill"], PAL["wash_edge"]
RAMP_DARK, RAMP_MID, RAMP_LIGHT = (
    PAL["ramp_dark"], PAL["ramp_mid"], PAL["ramp_light"])
ACCENT = PAL["accent"]

ORGC = {k: PAL[k] for k in ("kidney", "colon", "esophagus", "atrium")}

ORGTXT = {
    "kidney":    "#17456F",
    "colon":     "#2F6BA8",
    "esophagus": "#35689B",
    "atrium":    "#527FA8",
}

C_SAME = PAL["same"]
C_DIFF = PAL["diff"]
C_GRAY = PAL["gray"]
C_ACCENT = PAL["accent"]

ORGANS = ["kidney", "colon", "esophagus", "atrium"]
ORG_LABEL = {"kidney": "Kidney", "colon": "Colon",
             "esophagus": "Esophagus", "atrium": "Atrium"}
ORG_LABELS = [ORG_LABEL[o] for o in ORGANS]
