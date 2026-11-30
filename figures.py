#!/usr/bin/env python3
"""
Figures of the manuscript and Supplementary Material, drawn from the CSV
outputs of screening.py:

  retention_heatmap   Fig. fig:retention_heatmap (retention and feasibility
                      frequencies of each product direction)
  size_map            Fig. fig:size_map (configuration status over installed
                      P2X power and storage-to-power ratio, P_X2P = 2 P_P2X)
  size_map_ratio1/4   Supplementary Fig. S1 (power ratios 1 and 4)

Usage:
    python figures.py [results_directory] [figure_directory]
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch

LH2 = "Cryogenic liquid hydrogen storage"
LHB = "Cryogenic liquid hydrogen storage + gaseous buffer"
GH2 = "High-pressure gaseous storage"
LRC = "Lined rock cavern storage"
SHORT = {LHB: "LH$_2$+buffer", LH2: "LH$_2$ direct", GH2: "GH$_2$", LRC: "LRC"}
ORDER_S = [GH2, LHB, LH2, LRC]
ORDER_E = ["AWE", "PEM", "AEM", "SOE"]
PROD = ["spot", "mFRR_up", "mFRR_down", "aFRR_up", "aFRR_down", "FCR-N",
        "FCR-D_up", "FCR-D_down", "FFR_up"]
PLAB = ["Spot", "mFRR↑", "mFRR↓", "aFRR↑", "aFRR↓", "FCR-N", "FCR-D↑",
        "FCR-D↓", "FFR↑"]


def retention_heatmap(res, out):
    r = pd.read_csv(os.path.join(res, "retention_product_direction.csv"))
    cfgs = (r[["config", "electrolyzer", "storage"]].drop_duplicates()
            .assign(si=lambda d: d.storage.map(ORDER_S.index),
                    ei=lambda d: d.electrolyzer.map(ORDER_E.index))
            .sort_values(["si", "ei"]))
    rows = [f"{e} / {SHORT[s]} ({c})" for c, e, s in
            zip(cfgs.config, cfgs.electrolyzer, cfgs.storage)]
    cols = [(k, m) for k in ("P2X", "X2P") for m in PROD]

    def matrix(val):
        piv = r.pivot_table(index="config", columns=["pathway", "product"], values=val)
        return piv.loc[cfgs.config, cols].to_numpy()

    plt.rcParams.update({"font.family": "serif", "font.size": 8})
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 4.6), sharey=True,
                             constrained_layout=True)
    for ax, val, title in ((axes[0], "rho", r"(a) Retention frequency $\rho$"),
                           (axes[1], "rho_full",
                            r"(b) Feasibility frequency $\rho^{\mathrm{full}}$")):
        A = matrix(val)
        im = ax.imshow(A, vmin=0, vmax=1, cmap="Blues", aspect="auto")
        for (y, x), v in np.ndenumerate(A):
            txt = "0" if v == 0 else ("1" if v == 1 else f"{v:.2f}"[1:])
            ax.text(x, y, txt, ha="center", va="center", fontsize=5.5,
                    color="white" if v > 0.6 else "black")
        ax.set_xticks(range(len(cols)))
        ax.set_xticklabels(PLAB * 2, rotation=90, fontsize=6.5)
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels(rows, fontsize=6.5)
        ax.axvline(8.5, color="k", lw=1.0)
        for yb in (3.5, 7.5, 11.5):
            ax.axhline(yb, color="k", lw=0.6)
        ax.text(4, -0.9, "P2X pathway", ha="center", fontsize=7)
        ax.text(13, -0.9, "X2P pathway", ha="center", fontsize=7)
        ax.set_title(title, fontsize=8, pad=18)
        ax.tick_params(length=0)
    cb = fig.colorbar(im, ax=axes, shrink=0.5, pad=0.01)
    cb.ax.tick_params(labelsize=6.5)
    for ext in ("pdf", "svg", "png"):
        fig.savefig(f"{out}.{ext}", dpi=300)
    plt.close(fig)


def size_map(res, out, ratio=2, P0=10.0, R0=35.0):
    m = pd.read_csv(os.path.join(res, f"size_map_ratio{ratio:g}.csv"))
    st = [(GH2, "GH$_2$"), (LHB, "LH$_2$ + buffer"), (LH2, "LH$_2$ direct")]
    code = {"excluded": 0, "conditional": 1, "feasible": 2}
    cmap = ListedColormap(["#f2f2f2", "#9ecae1", "#08519c"])
    norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5], 3)
    plt.rcParams.update({"font.family": "serif", "font.size": 7.5})
    fig, axes = plt.subplots(3, 4, figsize=(7.2, 6.2), sharex=True, sharey=True,
                             constrained_layout=True)
    for r, (s, sl) in enumerate(st):
        for c, e in enumerate(ORDER_E):
            ax = axes[r, c]
            d = m[(m.storage == s) & (m.electrolyzer == e)]
            P = np.sort(d.P_p2x.unique()); R = np.sort(d.E_over_P.unique())
            Z = (d.assign(z=d.status.map(code))
                 .pivot_table(index="E_over_P", columns="P_p2x", values="z")
                 .loc[R, P].to_numpy())
            ax.pcolormesh(P, R, Z, cmap=cmap, norm=norm, shading="nearest",
                          rasterized=True)
            # P2X power at which the number of retained P2X directions changes
            k = d[np.isclose(d.E_over_P, R[np.argmin(abs(np.log(R / R0)))])]
            k = k.sort_values("P_p2x")
            n = k.n_p2x_retained.to_numpy(); pp = k.P_p2x.to_numpy()
            ax.text(pp[0] * 1.08, 1.25, f"{n[0]}", fontsize=5.5, va="bottom")
            for j in np.where(np.diff(n) != 0)[0]:
                x = np.sqrt(pp[j] * pp[j + 1])
                ax.axvline(x, color="k", lw=0.5, ls=":")
                ax.text(x * 1.08, 1.25, f"{n[j + 1]}", fontsize=5.5, va="bottom")
            ax.plot(P0, R0, marker="*", color="#e6550d", ms=7, mec="k", mew=0.4)
            ax.set_xscale("log"); ax.set_yscale("log")
            ax.set_xlim(P.min(), P.max()); ax.set_ylim(R.min(), R.max())
            if r == 0:
                ax.set_title(e, fontsize=8)
            if c == 0:
                ax.set_ylabel(f"{sl}\n$E_{{\\mathrm{{use}}}}/P_{{\\mathrm{{N,P2X}}}}$ (h)")
            if r == len(st) - 1:
                ax.set_xlabel("$P_{\\mathrm{N,P2X}}$ (MW)")
    fig.legend(handles=[Patch(color=cmap(2), label="Feasible"),
                        Patch(color=cmap(1), label="Conditional"),
                        Patch(facecolor=cmap(0), edgecolor="0.6", label="Excluded")],
               loc="outside lower center", ncol=3, frameon=False, fontsize=7)
    for ext in ("pdf", "png"):
        fig.savefig(f"{out}.{ext}", dpi=300)
    plt.close(fig)


def main(res="results", figdir=None):
    figdir = figdir or os.path.join(res, "figures")
    os.makedirs(figdir, exist_ok=True)
    retention_heatmap(res, os.path.join(figdir, "retention_heatmap"))
    size_map(res, os.path.join(figdir, "size_map"), 2)
    for ratio in (1, 4):
        if os.path.exists(os.path.join(res, f"size_map_ratio{ratio}.csv")):
            size_map(res, os.path.join(figdir, f"size_map_ratio{ratio}"), ratio)
    print("figures written to", figdir)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "results",
         sys.argv[2] if len(sys.argv) > 2 else None)
