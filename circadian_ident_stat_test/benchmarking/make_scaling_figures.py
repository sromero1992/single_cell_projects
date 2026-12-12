#!/usr/bin/env python3
# =============================================================================
# make_scaling_figures.py  -  TimeSCape / scRITMO / MetaCycle scaling figures.
#
# Produces:
#   figures/scaling_time.png      (1x3: time  vs cells / genes / cores)
#   figures/scaling_memory.png    (1x3: mem   vs cells / genes / cores)
#   figures/scaling_figure.png    (2x3 combined manuscript figure, panels A-F)
#
# Central line = MEDIAN across reps (robust to a throttled/warm-up outlier);
# shaded band  = min-max across reps. Timing on the CORES panel drops rep 1
# (cold-start / battery warm-up); memory uses all reps (RSS is throttle-stable).
# MetaCycle is core-independent -> flat reference in the cores panels.
# =============================================================================
import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

matplotlib.rcParams.update({
    "font.size": 13, "axes.titlesize": 15, "axes.labelsize": 13,
    "legend.fontsize": 11, "xtick.labelsize": 11, "ytick.labelsize": 11,
})
RESULTS, FIG = "results", "figures"
os.makedirs(FIG, exist_ok=True)
COL = {"TimeSCape": "#0072B2", "scRITMO": "#009E73", "MetaCycle": "#D55E00"}

D = pd.read_csv(os.path.join(RESULTS, "scaling_combined.csv"))
MEM = "peak_rss_mb"
for c in ("n_cells", "n_genes", "cores", "rep", "sec", MEM):
    if c in D:
        D[c] = pd.to_numeric(D[c], errors="coerce")

def agg(df, x, y):
    g = df.dropna(subset=[y]).groupby(x)[y]
    return pd.DataFrame({"x": g.median().index, "med": g.median().values,
                         "lo": g.min().values, "hi": g.max().values}).sort_values("x")

def draw(ax, a, color, label, ls="-", marker="o"):
    ax.fill_between(a["x"], a["lo"], a["hi"], color=color, alpha=0.15, lw=0, zorder=1)
    ax.plot(a["x"], a["med"], ls, marker=marker, color=color, label=label, ms=5, lw=2, zorder=3)

def genes_label():
    lv = sorted(D[D["sweep"] == "genes"]["n_cells"].dropna().unique())
    tag = " vs ".join(f"{int(round(v/1000))}k" for v in lv) if lv else "?"
    return f"{tag} cells"

def panel(ax, sweep, xcol, metric, xlabel, ylabel, logxy=True,
          flat_mc=False, trim_warmup=False):
    sub = D[D["sweep"] == sweep]
    for method in ("TimeSCape", "scRITMO"):
        m = sub[sub["method"] == method]
        if trim_warmup:
            m = m[m["rep"] >= 2]              # drop cold-start / battery warm-up
        a = agg(m, xcol, metric)
        if len(a):
            draw(ax, a, COL[method], method)
    mc = sub[sub["method"] == "MetaCycle"]
    if len(mc) and mc[metric].notna().any():
        if flat_mc:
            v = mc[metric].dropna()
            ax.axhspan(v.min(), v.max(), color=COL["MetaCycle"], alpha=0.12, lw=0)
            ax.axhline(v.median(), ls="--", lw=2, color=COL["MetaCycle"], label="MetaCycle (ref)")
        else:
            a = agg(mc, xcol, metric)
            if len(a):
                draw(ax, a, COL["MetaCycle"], "MetaCycle", marker="s")
    if logxy:
        ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(xlabel); ax.set_ylabel(ylabel)
    ax.grid(True, which="both", ls=":", alpha=0.4)
    ax.legend(frameon=False)

TIME_LAB, MEM_LAB = "wall-clock (s)", "peak RSS (MB)"
GL = genes_label()

def build_row(axs, metric, lab, kind):
    panel(axs[0], "cells", "n_cells", metric, "number of cells", lab)
    axs[0].set_title(f"{kind} vs cells (genes fixed)")
    panel(axs[1], "genes", "n_genes", metric, "number of genes", lab)
    axs[1].set_title(f"{kind} vs genes ({GL})")
    panel(axs[2], "cores", "cores", metric, "workers / cores", lab,
          logxy=False, flat_mc=True, trim_warmup=(metric == "sec"))
    axs[2].set_title(f"{kind} vs cores (full data)")

# --- standalone time + memory (kept for convenience) ---
for metric, lab, kind, fn in [("sec", TIME_LAB, "Runtime", "scaling_time.png"),
                              (MEM, MEM_LAB, "Memory", "scaling_memory.png")]:
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
    build_row(ax, metric, lab, kind)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, fn), dpi=300, facecolor="white")
    print("Wrote figures/" + fn)

# --- combined 2x3 manuscript figure, panels A-F ---
fig, ax = plt.subplots(2, 3, figsize=(16, 9))
build_row(ax[0], "sec", TIME_LAB, "Runtime")
build_row(ax[1], MEM, MEM_LAB, "Memory")
for a, letter in zip(ax.ravel(), "ABCDEF"):
    a.text(-0.12, 1.06, letter, transform=a.transAxes,
           fontsize=18, fontweight="bold", va="top", ha="right")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "scaling_figure.png"), dpi=300, facecolor="white")
print("Wrote figures/scaling_figure.png")
