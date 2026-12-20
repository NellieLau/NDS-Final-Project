"""Final figure set for main.typ, each drawn at the exact width it prints at (so text prints at 7-9 pt).

  file (Typst name)  slot in main.typ                              printed width
  fig1.png           Figure 2 (82% of 7.2 in)                       5.90 in
  fig3.png           Figure 3a-b (70% block, full row)              5.04 in
  fig2.png           Figure 3c (70% block, one of two cells)        2.46 in
  fig4.png           Figure 3d (same cell size)                     2.46 in
  fig5.png           Figure 4a-b (77% of 7.2 in)                    5.54 in

Uses the drawing code in paper_figs.py and dropin_figs.py (same folder); only the size and a few
labels change here. Run from allen_bo11_k/:  python final_figs.py [out_dir]
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent                     # folder holding paper_figs.py and dropin_figs.py
ROOT = Path(os.environ.get("NDS_ROOT", HERE if (HERE / "results/prof").exists() else Path.cwd()))   # allen_bo11_k/
P, D = {"__file__": str(ROOT / "paper_figs.py"), "__name__": "pf"}, {"__file__": str(ROOT / "dropin_figs.py"), "__name__": "df"}
exec((HERE / "paper_figs.py").read_text(), P)
exec((HERE / "dropin_figs.py").read_text(), D)
plt = P["plt"]

W_FIG2 = 0.82 * 7.2
W_3AB = 0.70 * 7.2
W_CELL = 0.70 * 7.2 / 2 - 4 / 72


def resize(fig, w, h):
    fig.set_size_inches(w, h)
    return D["fit_width"](fig, w)


def fig2():                        # Figure 2: noise modes
    fig = P["fig2"]()
    fig.axes[2].set_xlabel(r"Share of signal, $\cos^2(e_\alpha, \Delta\mu)$")   # same notation as the caption
    return resize(fig, W_FIG2, 1.72)


def fig3ab():                      # Figure 3a-b: gain model
    fig = P["fig4"]()
    ax = fig.axes[0]
    ax.set_xticklabels(["Additive\n($\\beta_i$)", "Uniform\n($k_i = 1$)", "Common\n($k$)", "Neuron-\nspec. ($k_i$)", "Mixed\n($k_i + \\beta_i$)"])
    fig.axes[1].get_legend().remove()
    fig.axes[1].legend(loc="upper left", handlelength=2.0, borderaxespad=0.1)
    for t in fig.axes[1].texts:
        if t.get_text().startswith("within-neuron"):
            t.set_text("$\\rho(b, \\mu) > 0$ in 30/30 mice\nmedian $\\rho$ = 0.25")
    return resize(fig, W_3AB, 2.15)


def fig3c(Rl):                     # Figure 3c: naive corrections (top-left kept free for the Typst letter "c")
    fig = P["fig3"](Rl)
    ax = fig.axes[0]
    for t in list(ax.texts):
        if t.get_text() == "median":
            t.remove()
    ax.set_xticklabels(["Original", "Regression\non $\\hat g$", "Division\nby $\\hat g$"])
    return resize(fig, W_CELL, 2.2)


def fig3d():                       # Figure 3d: simulation benchmark
    fig = D["fig3d"]()
    fig.axes[0].set_ylabel("Information\nrecovery error (%)")
    return D["fit_width"](fig, W_CELL)


def fig4ab():                      # Figure 4a-b: saturation
    return D["fit_width"](D["fig4ab"](), D["W_4AB"])


FIGS = [("fig1.png", fig2, W_FIG2), ("fig3.png", fig3ab, W_3AB), ("fig2.png", "fig3c", W_CELL),
        ("fig4.png", fig3d, W_CELL), ("fig5.png", fig4ab, D["W_4AB"])]

if __name__ == "__main__":
    out = Path(sys.argv[1] if len(sys.argv) > 1 else "final_figs"); out.mkdir(parents=True, exist_ok=True)
    Rl = P["real_load"]()
    for name, f, w in FIGS:
        fig = fig3c(Rl) if f == "fig3c" else f()
        fig.savefig(out / name, dpi=600)
        plt.close(fig)
        print("wrote", out / name)
