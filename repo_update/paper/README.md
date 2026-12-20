# Paper source

`main.typ` is the Typst source of the submitted paper (the PDF was submitted on Brightspace). It pulls `@preview/cetz:0.5.3` from the Typst package registry.

| File | Paper figure | Drawn by |
|---|---|---|
| `fig1.png` | Figure 2 (noise modes) | `allen_bo11_k/paper_figures/final_figs.py` |
| `fig3.png` | Figure 3a–b (gain model) | same |
| `fig2.png` | Figure 3c (naive corrections) | same |
| `fig4.png` | Figure 3d (simulation benchmark) | same |
| `fig5.png` | Figure 4a–b (saturation) | same |

Figures 1 and 4c are drawn in Typst itself (CeTZ). The proofs cited as Appendix A2–A6 are in [`extended/lean_proofs/appendix_proofs.md`](../extended/lean_proofs/appendix_proofs.md).

```bash
typst compile main.typ paper.pdf
```
