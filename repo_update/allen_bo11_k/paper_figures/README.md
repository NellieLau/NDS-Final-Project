# Paper figures (main.typ)

Each figure is drawn at the exact width it prints at in the paper, so text prints at 7–9 pt.

Run from `allen_bo11_k/`:

```bash
python paper_figures/final_figs.py paper_figures/out
```

| Output | Paper slot |
|---|---|
| `fig1.png` | Figure 2 (noise modes) |
| `fig3.png` | Figure 3a–b (gain model) |
| `fig2.png` | Figure 3c (naive corrections) |
| `fig4.png` | Figure 3d (simulation benchmark) |
| `fig5.png` | Figure 4a–b (saturation) |

Inputs are the committed results under `results/prof/` and `src/nds/site/main_data.json`. No raw data is needed.
