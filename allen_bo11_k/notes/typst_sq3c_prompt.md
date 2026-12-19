You are editing our QDAFI paper in Typst (NDS final project, Allen V1). Task: draw panel **c of the SQ3 figure natively in Typst with cetz**, and put it under panels a and b in one `#figure`. Presentation only: do not change any number.

## Files (upload them to the Typst project under figs/)
- `figs/F_sq3_ab.svg`: SQ3 panels a and b (matplotlib). Use as is.
- `figs/F_sq3_decomp.png`: matplotlib version of panel c. This is the **visual target**. Do not include it in the paper. If cetz is not workable, fall back to `figs/F_sq3_decomp.svg`.

## Layout of panel c
- Full text width, about 3.5–4 cm high. Three parts, left to right, widths about 1.2 : 1 : 1.
- A bold "c" at the top left.
- Three short titles on one baseline:
  - "Direction of $hat(g)$"
  - "Noise along $hat(u)$"
  - "Correlated noise along $hat(u)$"
- No axes, no gridlines, no legend, no other text.
- Font: the same family and apparent size as the labels in `F_sq3_ab.svg` (DejaVu Sans if available, else the paper's sans font). Titles regular weight; percentages bold.
- Colours:

| Role | Hex |
|---|---|
| light grey (independent) | `#d5dcdf` |
| dark grey (correlated, other) | `#56666f` |
| red (ĝ along the signal) | `#b4432f` |
| grey component arrow | `#9aa6ab` |
| ink | `#15222b` |
| stimulus A | `#a6761d` |
| stimulus B | `#1b7f8a` |

## Part 1: geometry (real medians over 30 mice)
Units are the norm of the mean response. x = mean-response axis m̂, y = signal axis û. Aspect 1:1. Visible region x ∈ [−0.72, 0.66], y ∈ [−0.56, 0.56].
- **Means:** stimulus A at (0, −0.258), B at (0, +0.258). Filled dots, radius ≈ 0.025, in the stimulus colours.
- **Noise ellipses (2 SD):** centred on each mean. Semi-axes 0.473 (major) × 0.195 (minor). Major axis rotated −15.5° for A and +15.1° for B (counter-clockwise from +x). Fill in the stimulus colour at 13% opacity; stroke the same colour, thin, about 40% opacity.
- **Δμ:** a thin double-headed ink arrow from A to B along x = 0, stopping about 0.03 short of each dot. Label "$Delta mu$" just left of its midpoint.
- **ĝ displacement at B:** a double-headed ink arrow from B − v to B + v, with v = (0.294, 0.072), which is ±2 SD of ĝ.
- **Its two components, drawn from B:**
  - a thick grey (`#9aa6ab`) arrow from B to B + (0.294, 0);
  - a thick red arrow from B + (0.294, 0) to B + v.
  - The red one is short; that is the real proportion, so do not enlarge it.
- **Labels:**
  - bold "93%" in dark grey, just below the grey arrow;
  - bold "7%" in red, just right of the red arrow;
  - "$hat(g)$" just above the tip of B + v.
- **Axis glyph, bottom left:** two thin grey (`#56666f`) arrows of length 0.22 from (−0.66, −0.52), one pointing right (label "$hat(m)$") and one pointing up (label "$hat(u)$").

## Part 2: donut "Noise along û"
- Outer radius 1, inner radius 0.62.
- Thin white separators between sectors.
- Angles counter-clockwise from +x:

| Sector | From | To | Share |
|---|---|---|---|
| red | −48.3° | −2.5° | 12.7% |
| dark grey | −2.5° | 48.3° | 14.1% |
| light grey | 48.3° | 311.7° | 73.2% |

- Centre: bold "73%" in dark grey, with "independent" in small regular text below it.
- Just outside the ring at about 56°: bold "27% correlated" in dark grey.

## Part 3: donut "Correlated noise along û"
- Same radii as Part 2.

| Sector | From | To | Share | Position |
|---|---|---|---|---|
| red | 184.7° | 355.3° | 47.4% | bottom half |
| dark grey | 355.3° | 544.7° (= 184.7°) | 52.6% | top half |

- White bold "47%" inside the red ring at (0, −0.81); white bold "53%" inside the dark ring at (0, 0.81).
- Outside the ring: "$hat(g)$" in red at the lower right; "other" in dark grey at the upper right.
- Centre: "$q$", and below it bold red "−53%".

## Connectors
Two thin dashed grey lines:
- from the outer edge of Part 2's correlated sector, at (cos 48.3°, sin 48.3°), to Part 3's outer ring at 115°;
- from (cos −48.3°, sin −48.3°) to Part 3's outer ring at 245°.

## Assembly
```typst
#import "@preview/cetz:0.3.4": canvas, draw   // use the cetz version already in the project; check its manual for arc / merge-path
#let sq3c() = canvas(length: 1cm, { /* parts 1–3 + connectors */ })

#figure(
  stack(dir: ttb, spacing: 4pt,
    image("figs/F_sq3_ab.svg", width: 100%),
    sq3c(),
  ),
  caption: [ ... caption below ... ],
) <fig-sq3>
```
- Draw each donut sector as a closed path: outer arc, line, inner arc reversed. Use `draw.merge-path(close: true, fill: …)`, or the equivalent for the cetz version in the project.
- Render, compare side by side with `F_sq3_decomp.png`, and fix overlaps.
- Keep the whole paper within 5 pages.

## Caption (replace the SQ3 figure caption)
**Stimulus-dependent subtraction of the shared gain roughly halves V1 saturation.** Real V1, 30 mice.

**(a)** Median I(N) of the 23 mice with N ≥ 50 (log–log; shading = IQR). Dashed lines show the saturation model I₀N/(1+qN), with q the median of the per-mouse q and I₀ fitted to the median curve over N = 10–50, then extrapolated. Dots mark n½: original 397 (95% CI 260–1,005), subtraction 848 (95% CI > 461); bootstrap over mice.

**(b)** Per-mouse q, lower after subtraction in 26/30 mice; median 2.52 → 1.18 ×10⁻³ (Wilcoxon p = 2.6 × 10⁻⁷). Diamonds show the same subtraction with ĝ shuffled within condition (median Δq +0.02).

**(c)** Left: median ĝ-driven displacement (±2 SD of ĝ) at stimulus B in the plane of the mean-response axis m̂ and the signal axis û; 93% of its variance lies along m̂ and 7% along û. Middle: noise variance along û at the full recorded N. 73% (95% CI 67–84%) is independent across neurons (û′Σ_diag û) and averages out as N grows; 27% is correlated (û′(Σ−Σ_diag)û) and sets q. Right: subtraction removes 47% (95% CI 42–55%) of the correlated part (red, ĝ-driven), and the median q drops by 53% (95% CI 23–103%). Medians over mice; CIs are bootstrap over mice.

## Body text for SQ3 (insert after the sentences on panels a–b; adjust Fig. numbering)
Why does removing a gain that is mostly orthogonal to the signal halve saturation? Most of the ĝ-driven variance lies along the mean-response axis (93%; @fig-sq3, panel c, left), where it does not affect discrimination. Along the signal axis, 73% of the noise is independent across neurons and averages out as N grows. Only the correlated remainder (27%) limits information, and the gain accounts for about half of it (47%, 95% CI 42–55%; @fig-sq3, panel c, right). This matches the 53% drop in q. The other half is correlated noise that ĝ does not capture, which explains the saturation that remains (q > 0 in 20/30 mice).
