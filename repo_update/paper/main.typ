#import "@preview/cetz:0.5.3"

#set page(
  paper: "us-letter",
  columns: 2,
  margin: (x: 0.65in, y: 0.65in),
  numbering: "1",
)
#set text(font: "New Computer Modern", size: 9.5pt)
#set par(justify: true, leading: 0.55em)
#set heading(numbering: "I.")
#set columns(gutter: 14pt)
#set figure(supplement: [Figure], gap: 5pt)
#set place(clearance: 12pt)   // CHANGED: more space between figure captions and body text
#show figure.caption: it => align(left, block(width: 100%)[#set par(justify: true, leading: 0.7em); #set text(font: ("Arial", "Liberation Sans"), size: 8pt, fill: luma(85)); *#it.supplement #context it.counter.display(it.numbering).* #it.body])
#show ref: it => {
  let el = it.element
  if el != none and el.func() == figure {
    let n = numbering(el.numbering, ..el.counter.at(el.location()))
    link(el.location())[Fig. #n#if it.supplement not in (auto, none) [#it.supplement]]
  } else { it }
}
// TEMPORARY: edits are shown in red. To turn everything black, change the next line to: #let new(body) = body
#let new(body) = body

// ===== SQ3 panel c (native cetz) =====
#let sq3c() = {
  let ink = rgb("#15222b"); let lg = rgb("#d5dcdf"); let dg = rgb("#56666f")
  let rd = rgb("#b4432f"); let ga = rgb("#9aa6ab"); let cA = rgb("#a6761d"); let cB = rgb("#1b7f8a")
  let ff = ("Arial", "Liberation Sans")   // same font as the other figures
  let tx(body, size: 7.5pt, fill: ink, weight: "regular") = text(font: ff, size: size, fill: fill, weight: weight, body)
  // CHANGED: length 1cm -> 0.78cm (panel c as wide as panels a-b at 80% width)
  cetz.canvas(length: 0.78cm, {
    import cetz.draw: *
    let cy = 1.7
    let R = 1.45
    let ri = 0.62 * R
    let c1 = 3.375
    let c2 = 9.56
    let c3 = 15.19
    let s = 3.0
    let P(x, y) = (c1 + 0.073 + s * x, cy + s * y)
    rect((0, 0), (18, 3.95), stroke: none)
    content((0.05, 3.7), anchor: "west", tx(size: 9pt, weight: "bold")[c])
    content((c1, 3.7), tx(size: 8pt)[Direction of $hat(g)$])
    content((c2, 3.7), tx(size: 8pt)[Noise along $hat(u)$])
    content((c3, 3.7), tx(size: 8pt)[Correlated noise along $hat(u)$])

    // part 1: geometry
    let ell(center, ang, col) = group({
      translate(center)
      rotate(ang * 1deg)
      circle((0, 0), radius: (0.473 * s, 0.195 * s), fill: col.transparentize(87%), stroke: 0.5pt + col.transparentize(60%))
    })
    ell(P(0, -0.258), -15.5, cA)
    ell(P(0, 0.258), 15.1, cB)
    circle(P(0, -0.258), radius: 0.025 * s, fill: cA, stroke: none)
    circle(P(0, 0.258), radius: 0.025 * s, fill: cB, stroke: none)
    line(P(0, -0.228), P(0, 0.228), stroke: 0.7pt + ink, mark: (start: "stealth", end: "stealth", fill: ink, scale: 0.35))
    content(P(-0.02, 0), anchor: "east", tx(size: 8pt)[$Delta mu$])
    line(P(-0.294, 0.186), P(0.294, 0.33), stroke: 0.7pt + ink, mark: (start: "stealth", end: "stealth", fill: ink, scale: 0.35))
    line(P(0, 0.258), P(0.294, 0.258), stroke: 2.2pt + ga, mark: (end: "stealth", fill: ga, scale: 0.3))
    line(P(0.294, 0.258), P(0.294, 0.33), stroke: 2.2pt + rd, mark: (end: "stealth", fill: rd, scale: 0.3))
    content(P(0.15, 0.19), anchor: "north", tx(size: 9pt, fill: dg, weight: "bold")[93%])
    content(P(0.325, 0.30), anchor: "west", tx(size: 9pt, fill: rd, weight: "bold")[7%])
    content(P(0.294, 0.39), anchor: "south", tx(size: 8pt)[$hat(g)$])
    let o = P(-0.66, -0.52)
    let L = 0.22 * s
    line(o, (o.at(0) + L, o.at(1)), stroke: 0.6pt + dg, mark: (end: "stealth", fill: dg, scale: 0.35))
    line(o, (o.at(0), o.at(1) + L), stroke: 0.6pt + dg, mark: (end: "stealth", fill: dg, scale: 0.35))
    content((o.at(0) + L + 0.06, o.at(1)), anchor: "west", tx(size: 7.5pt, fill: dg)[$hat(m)$])
    content((o.at(0), o.at(1) + L + 0.05), anchor: "south", tx(size: 7.5pt, fill: dg)[$hat(u)$])

    // donuts
    let sector(c, a0, a1, col) = {
      let n = 48
      let pts = ()
      for i in range(n + 1) {
        let a = (a0 + (a1 - a0) * i / n) * 1deg
        pts.push((c + R * calc.cos(a), cy + R * calc.sin(a)))
      }
      for i in range(n + 1) {
        let a = (a1 - (a1 - a0) * i / n) * 1deg
        pts.push((c + ri * calc.cos(a), cy + ri * calc.sin(a)))
      }
      line(..pts, close: true, fill: col, stroke: white + 0.8pt)
    }
    sector(c2, 48.3, 311.7, lg)
    sector(c2, -48.3, -2.5, rd)
    sector(c2, -2.5, 48.3, dg)
    content((c2, cy + 0.2), tx(size: 10pt, fill: dg, weight: "bold")[73%])
    content((c2, cy - 0.28), tx(size: 6.5pt, fill: dg)[independent])
    content((c2 + (R + 0.1) * calc.cos(56deg), cy + (R + 0.1) * calc.sin(56deg)), anchor: "south-west", tx(size: 8pt, fill: dg, weight: "bold")[27% correlated])

    sector(c3, 184.7, 355.3, rd)
    sector(c3, 355.3, 544.7, dg)
    content((c3, cy - 0.81 * R), tx(size: 9pt, fill: white, weight: "bold")[47%])
    content((c3, cy + 0.81 * R), tx(size: 9pt, fill: white, weight: "bold")[53%])
    content((c3 + 0.8 * R, cy - 0.85 * R), anchor: "north-west", tx(size: 8pt, fill: rd)[$hat(g)$])
    content((c3 + 0.8 * R, cy + 0.85 * R), anchor: "south-west", tx(size: 8pt, fill: dg)[other])
    content((c3, cy + 0.25), tx(size: 8pt)[$q$])
    content((c3, cy - 0.22), tx(size: 9pt, fill: rd, weight: "bold")[−53%])

    // connectors
    let dash = (paint: dg, thickness: 0.5pt, dash: "dashed")
    line((c2 + R * calc.cos(48.3deg), cy + R * calc.sin(48.3deg)), (c3 + R * calc.cos(115deg), cy + R * calc.sin(115deg)), stroke: dash)
    line((c2 + R * calc.cos(-48.3deg), cy + R * calc.sin(-48.3deg)), (c3 + R * calc.cos(245deg), cy + R * calc.sin(245deg)), stroke: dash)
  })
}


#place(top + center, scope: "parent", float: true, clearance: 12pt)[
// 标题与作者区（跨栏）
#align(center)[
  #text(size: 16pt, weight: "bold")[
    Shared Gain and Information Saturation in Mouse V1
  ]
  #v(0.4em)
  #text(size: 10pt)[Xinyu Liu, Qianyin Tan] \
  #text(size: 9pt, style: "italic")[New York University / DS-GA 3001 Neural Data Science]
]

#v(0.6em)

// Abstract 跨栏灰框
#block(
  fill: luma(242),
  inset: 10pt,
  radius: 4pt,
  width: 100%,
)[
  #set align(left)   // CHANGED: abstract text left-aligned (justified), not centered
  #set par(justify: true)
  #text(weight: "bold")[Abstract — ]
  In mouse primary visual cortex (V1), encoded visual information saturates as population size grows. This limit is linked to correlated noise, but the identity of V1’s dominant noise mode and its role in saturation remain unclear. We hypothesized that it reflects brain-wide shared gain driven by behavioral state. Using Neuropixels recordings from 30 mice (Allen Brain Observatory), we combined principal component analysis (PCA), cross-validated model comparison, and simulation-validated stimulus-dependent subtraction to characterize and remove this gain. Brain-wide gain aligns closely with V1’s dominant noise mode ($|cos(e_1, beta)| = 0.94$) and acts through neuron-specific multiplicative modulation. Removing it reduces saturation strength $q$ by 53%, roughly doubles the extrapolated half-saturation population size ($n_(1 slash 2) approx 397 arrow.r 848$ neurons), and increases information by 43%: brain-wide multiplicative gain accounts for roughly half of V1’s measured information saturation.
]
]

= Question (Q)

Aggregating neural responses across progressively larger populations is expected to improve stimulus discrimination: under independent noise, linear Fisher information $I(N)$ grows linearly with population size $N$ ($I(N) = I_0 N$). However, large-scale recordings in mouse primary visual cortex (V1) show that $I(N)$ bends below this linear trajectory and approaches a finite ceiling, a phenomenon known as *information saturation*, well described by $I(N) = (I_0 N) / (1 + epsilon N) arrow.r I_0 / epsilon$ (Rumyantsev et al., 2020; Kafashan et al., 2021). Rumyantsev et al. (2020) found that V1’s largest noise mode is nearly orthogonal to the stimulus signal, yet its physiological identity remained unknown, and trials with locomotion were excluded from their analysis. In awake animals, however, global fluctuations in behavioral state (such as locomotion and arousal) simultaneously scale firing rates across the brain—a common modulatory factor we refer to as *shared gain*. This raises our central question: *Do brain-wide shared gain fluctuations contribute to information saturation in mouse V1?* To understand the underlying mechanism linking gain and saturation, we break this down into three linked sub-questions: (i) whether brain-wide shared gain constitutes V1’s dominant noise mode; (ii) whether it acts additively or multiplicatively and, consequently, how it should be removed without biasing information estimates; and (iii) how much V1’s information saturation changes once this gain is removed with a validated correction.

= Data and Methods (D)

*Dataset and area selection.* We analyzed simultaneous Neuropixels recordings from 30 mice in the Allen Brain Observatory (#new[Brain Observatory 1.1 stimulus set]; Siegle et al., 2021) viewing drifting gratings (8 directions $times$ 5 temporal frequencies, #new[$approx$15 repeats per condition]). This dataset retains locomotion trials and includes simultaneous non-visual recordings (median 287 units/mouse), providing an independent estimate of brain-wide state. Across the 8 visual areas recorded with at least 30 units (six cortical, two thalamic), only V1 exhibited significant information saturation (#new[21/30 mice with $q > 0$; one-sided $t$-test, $P = 0.003$; per-area table in Appendix A1]), motivating our focus on V1.

*Brain-wide gain and noise-mode alignment.* To test whether brain-wide gain constitutes V1’s dominant noise mode, we first estimated trial-by-trial shared gain $hat(g)_t$ from non-visual units ($cal(R)$) as the population rate divided by its leave-one-out condition mean,
$ hat(g)_t = (sum_(j in cal(R)) r_(t,j)) / (sum_(j in cal(R)) macron(mu)_(c(t),j)^((-t))) $
and computed each V1 neuron’s linear gain sensitivity $beta_i$ (the regression slope of its within-condition residuals onto $hat(g)_t$). We then performed PCA on V1’s pooled within-condition noise covariance and measured variance share, signal-projection share, and cosine alignment $|cos(e_alpha, beta)|$ as a function of noise mode $alpha$, benchmarked against within-condition shuffled $hat(g)_t$ controls.

*Gain modulation models.* Next, we separated how gain _modulates_ V1 responses from how it should be _removed_. Letting $z_t = g_t - macron(g)$ denote the centered gain fluctuation, we first contrasted two core generative mechanisms—additive and multiplicative modulation:
$ "Additive:" & quad r_(i t) = mu_i(s_t) + beta_i z_t + eta_(i t) \
  "Multiplicative:" & quad r_(i t) = mu_i(s_t)(1 + k_i z_t) + eta_(i t) $
To test whether multiplicative scaling is uniform or neuron-specific, and whether an additive component is also present, we expanded these into five candidate models (additive $beta_i$, uniform $k_i = 1$, common $k$, neuron-specific $k_i$, and mixed $k_i + beta_i$). We evaluated 10-fold cross-validated $R^2$ on unseen trials and tested whether each neuron’s gain slope $b_i(s)$ increased with its condition mean firing rate $mu_i(s)$ across split trial halves.

*Gain correction methods.* Separate from the modulation models, we evaluated four ways to remove shared gain—two simple baselines (additive regression and uniform division) and two neuron-specific multiplicative corrections:
$ "Additive regression:" & quad tilde(r)_(i t) = r_(i t) - hat(beta)_i hat(z)_t \
  "Uniform division:" & quad tilde(r)_(i t) = r_(i t) / hat(g)_t \
  "Neuron-specific division:" & quad tilde(r)_(i t) = r_(i t) / (1 + hat(k)_i hat(z)_t) \
  "Stimulus-dependent subtraction:" & quad tilde(r)_(i t) = r_(i t) - hat(k)_i hat(z)_t hat(mu)_i(s_t) $
Although the last two methods target the same neuron-specific multiplicative gain, they treat private noise ($eta_(i t)$) differently: division rescales the entire response (including $eta_(i t)$), whereas subtraction removes only the estimated gain term and leaves $eta_(i t)$ untouched. #new[With known parameters this difference can be stated exactly: if private-noise variance scales as $d_(i t)^gamma$ with $d_(i t) = 1 + k_i z_t$, subtraction and division leave residual variances proportional to $bb(E)[d^gamma]$ and $bb(E)[d^(gamma - 2)]$, so subtraction is exact at $gamma = 0$, division is exact at $gamma = 2$, and we proved that the better method switches exactly once, at a crossover $gamma^* in [1, 2]$ (Appendix A2).] Because the true gain-free information is unknown in real V1, we validated the three multiplicative corrections in matched simulations with known ground truth across multiple private-noise regimes, measuring information-recovery error. As a null control, we reran the chosen correction on real data with $hat(g)_t$ shuffled within condition, which should leave $q$ unchanged.

*Information saturation before and after correction.* Finally, to quantify how much shared gain contributes to information saturation, we measured bias-corrected linear Fisher information $I(N)$ (Kanitscheider et al., 2015) as a function of population size $N$ for both original and gain-corrected V1 responses. For each mouse, $I(N)$ was computed for discriminating adjacent $45 degree$ grating directions, averaged across all 8 direction pairs and 400 random neuron orderings. We then fit each mouse’s curve using the saturation model and its equivalent linear form:
$ I(N) = (I_0 N) / (1 + epsilon N) arrow.l.r.double 1 / I(N) = 1 / (I_0 N) + q / I_0 $
From this fit, we extracted saturation strength $q = epsilon = 1 / n_(1 slash 2)$ (in units of $"neuron"^(-1)$, reported as multiples of $10^(-3)$; larger $q$ indicates stronger, earlier saturation) and the extrapolated half-saturation population size $n_(1 slash 2) = 1 / q$. Paired before-versus-after changes in $q$ and full-population $I(N)$ across all 30 mice were evaluated using Wilcoxon signed-rank tests. #new[We also proved that, for exact (not finite-trial) information, when neurons differ only in how much information each carries (independent private noise plus a rank-one information-limiting term), an intercept fitted to $1 slash I$ averaged over random neuron orderings can only underestimate the true $epsilon$, so heterogeneity among neurons cannot by itself create apparent saturation (Appendix A3; our pipeline averages $I$ before inverting, for which simulations showed the same direction).]

= Rationale (A)



*Dominant noise mode and signal-aligned gain.* If brain-wide gain is the dominant noise in V1, the largest noise mode should align closely with each neuron’s gain coupling $beta_i$. A multiplicative gain contributes two parts: a large component along the mean response, nearly orthogonal to the signal, and a small component directly along the signal direction. Only the second cannot be averaged out by adding neurons, so the largest noise mode itself should carry little signal energy, while the gain can still limit information through its signal-aligned part (#new[@fig-geometry[a]]).

#figure(
  placement: top,
  scope: "parent",
  {
    // CHANGED (font): one sans-serif family for figure text, to match the matplotlib figures
    set text(font: ("Arial", "Liberation Sans", "Helvetica"))   // same font as Figs 2-6
    // ===== shared variables: single source of truth for all three panels =====
    let c-mult = rgb("#7A4EAB"); let c-add = rgb("#1F9E89")
    let u = 0.8cm   // CHANGED: 0.95cm -> 0.8cm (smaller drawing, titles scale with it)
    let c-s1 = rgb("#3B6FB6")      // blue  = stimulus s1 only
    let c-s2 = rgb("#D96B27")      // orange = stimulus s2 only
    let c-ink = luma(55)           // axes, rays, neutral text
    let c-gray = luma(140)         // additive (parallel) segments
    let c-bad = rgb("#A94A4A")
    let c-bad-bg = rgb("#F8EBEB")
    let c-good = rgb("#3F8556")
    let c-good-bg = rgb("#E9F4EC")
    let m1 = (1.65, 2.65)          // mean response to s1
    let m2 = (2.65, 1.65)          // mean response to s2
    let ax-x = 4.4                 // r1 axis length
    let ax-y = 4.1                 // r2 axis length
    let bnd-a = (0.6, 0.6)         // decision boundary, start
    let bnd-b = (3.9, 3.9)         // decision boundary, end
    let r0 = 0.52                  // original noise radius (b, c)
    let r-inf = 0.92               // inflated noise radius (b only)
    let ell = (1.05, 0.32)         // gain-noise ellipse semi-axes (a)

    // overlap lens of the two inflated circles (panel b)
    let dx = m2.at(0) - m1.at(0)
    let dy = m2.at(1) - m1.at(1)
    let dd = calc.sqrt(dx * dx + dy * dy)
    let th = calc.acos((dd / 2) / r-inf)
    let phi = calc.atan2(dx, dy)
    let nn = 24
    let lens = ()
    for i in range(0, nn + 1) {
      let a = phi - th + i * (2 * th / nn)
      lens.push((m1.at(0) + r-inf * calc.cos(a), m1.at(1) + r-inf * calc.sin(a)))
    }
    for i in range(0, nn + 1) {
      let a = phi + 180deg - th + i * (2 * th / nn)
      lens.push((m2.at(0) + r-inf * calc.cos(a), m2.at(1) + r-inf * calc.sin(a)))
    }

    // ===== shared building blocks =====
    // CHANGED: formula row removed from b and c, so the bounding box (6.55 -> 5.2) and the title (6.5 -> 5.15)
    // move down to sit directly above the axes; the whole drawing moves up relative to its title.
    let fr-axes(title, formula, w: 4.62, tw: 3.7cm) = {
      import cetz.draw: *
      rect((-0.22, -0.55), (w, 5.2), stroke: none)   // fixed bounding box, identical for all panels
      content((-0.2, 5.15), anchor: "north-west",
        box(width: tw, align(left, par(justify: false, leading: 0.4em, text(size: 7pt, weight: "bold", title)))))
      if formula != none {
        content(((w - 0.22) / 2, 4.6), anchor: "center", text(size: 9pt, fill: c-ink, formula))
      }
      line((0, 0), (ax-x, 0), stroke: 0.8pt + c-ink, mark: (end: "stealth", fill: c-ink, scale: 0.45))
      line((0, 0), (0, ax-y), stroke: 0.8pt + c-ink, mark: (end: "stealth", fill: c-ink, scale: 0.45))
      content((ax-x, -0.2), anchor: "north-east", text(size: 7pt)[$r_1$])
      content((-0.12, ax-y), anchor: "north-east", text(size: 7pt)[$r_2$])
    }
    let mean-dot(p, col) = {
      import cetz.draw: *
      circle(p, radius: 0.08, fill: col, stroke: 0.7pt + white)
    }
    let ghost-noise(p, col) = {
      import cetz.draw: *
      circle(p, radius: r0, stroke: (paint: col.lighten(50%), thickness: 2pt, dash: "dashed"))
    }
    let decision-boundary() = {
      import cetz.draw: *
      line(bnd-a, bnd-b, stroke: (paint: c-ink, thickness: 0.8pt, dash: "dotted"))
    }

    // ===== panel a =====
    let ang1 = calc.atan2(m1.at(0), m1.at(1))
    let ang2 = calc.atan2(m2.at(0), m2.at(1))
    let panel-a() = {
      import cetz.draw: *
      fr-axes([a#h(0.6em)Gain noise is radial; additive noise is parallel], none)
      content((-0.1, -0.1), anchor: "north-east", text(size: 7pt)[0])
      // multiplicative: rays from the origin through each mean
      line((0, 0), (m1.at(0) * 1.5, m1.at(1) * 1.5), stroke: 0.9pt + c-mult)
      line((0, 0), (m2.at(0) * 1.5, m2.at(1) * 1.5), stroke: 0.9pt + c-mult)
      // additive: dashed segments, parallel to each other
      let half = 0.95
      for m in (m1, m2) {
        line((m.at(0) - half, m.at(1) - half), (m.at(0) + half, m.at(1) + half),
          stroke: (paint: c-add, thickness: 1pt, dash: "dashed"))
      }
      // gain-driven noise ellipses (elongated along each ray)
      for (m, a, col) in ((m1, ang1, c-s1), (m2, ang2, c-s2)) {
        group({
          translate(m)
          rotate(a)
          circle((0, 0), radius: ell, fill: col.transparentize(82%), stroke: 0.9pt + col)
        })
      }
      mean-dot(m1, c-s1)
      mean-dot(m2, c-s2)
      content((1.4, 3.15), anchor: "east", text(size: 7pt, fill: c-s1, weight: "bold")[$mu(s_1)$])
      content((3.0, 1.08), anchor: "north", text(size: 7pt, fill: c-s2, weight: "bold")[$mu(s_2)$])
      // signal difference arrow and label (label sits beside the arrow, not on it)
      line((1.78, 2.52), (2.52, 1.78), stroke: 1pt + black,
        mark: (start: "stealth", end: "stealth", fill: black, scale: 0.4))
      content((2.3, 2.3), anchor: "south-west", text(size: 7pt, weight: "bold")[signal $Delta mu$])
    }

    // ===== panel b =====
    let before-ell(m, a, col) = {
      import cetz.draw: *
      group({
        translate(m)
        rotate(a)
        circle((0, 0), radius: ell, fill: none, stroke: (paint: col, thickness: 0.8pt, dash: "dashed"))
      })
    }
    let faint-add(m) = {
      import cetz.draw: *
      line((m.at(0) - 0.95, m.at(1) - 0.95), (m.at(0) + 0.95, m.at(1) + 0.95),
        stroke: (paint: c-add.transparentize(55%), thickness: 0.8pt, dash: "dashed"))
    }
    let faint-ray(m) = {
      import cetz.draw: *
      line((0, 0), (m.at(0) * 1.5, m.at(1) * 1.5), stroke: 0.8pt + c-mult.transparentize(55%))
    }
    let radial-arrows(m) = {
      import cetz.draw: *
      let n = calc.sqrt(m.at(0) * m.at(0) + m.at(1) * m.at(1))
      let ux = m.at(0) / n
      let uy = m.at(1) / n
      for sgn in (1, -1) {
        line((m.at(0) + sgn * 1.05 * ux, m.at(1) + sgn * 1.05 * uy), (m.at(0) + sgn * 0.2 * ux, m.at(1) + sgn * 0.2 * uy),
          stroke: 1.1pt + c-mult, mark: (end: "stealth", fill: c-mult, scale: 0.4))
      }
    }
    let ba-labels() = {
      import cetz.draw: *
      content((0.85, 2.1), anchor: "east", text(size: 6.5pt, fill: c-ink)[before])
      line((0.88, 2.1), (1.03, 1.98), stroke: 0.6pt + c-ink)
      content((0.85, 3.35), anchor: "east", text(size: 6.5pt, fill: c-ink)[after])
      line((0.88, 3.33), (1.155, 3.145), stroke: 0.6pt + c-ink)
    }
    // CHANGED: formulas removed from panels b and c (now stated in the caption)
    let panel-b() = {
      import cetz.draw: *
      fr-axes([b#h(0.6em)Divisive removal rescales the response along the radial direction], none)
      faint-add(m1)
      faint-add(m2)
      faint-ray(m1)
      faint-ray(m2)
      before-ell(m1, ang1, c-s1)
      before-ell(m2, ang2, c-s2)
      circle(m1, radius: 0.7, fill: c-s1.transparentize(86%), stroke: 1.2pt + c-s1)
      circle(m2, radius: 0.7, fill: c-s2.transparentize(86%), stroke: 1.2pt + c-s2)
      radial-arrows(m1)
      radial-arrows(m2)
      mean-dot(m1, c-s1)
      mean-dot(m2, c-s2)
    }
    let panel-c() = {
      import cetz.draw: *
      fr-axes(w: 5.6, tw: 4.45cm, [c#h(0.6em)Subtraction removes only the gain term along the radial direction], none)
      faint-add(m1)
      faint-add(m2)
      faint-ray(m1)
      faint-ray(m2)
      before-ell(m1, ang1, c-s1)
      before-ell(m2, ang2, c-s2)
      circle(m1, radius: r0, fill: c-s1.transparentize(86%), stroke: 1.2pt + c-s1)
      circle(m2, radius: r0, fill: c-s2.transparentize(86%), stroke: 1.2pt + c-s2)
      radial-arrows(m1)
      radial-arrows(m2)
      mean-dot(m1, c-s1)
      mean-dot(m2, c-s2)
    }

    let graphic = stack(dir: ttb, spacing: 5pt, grid(
      columns: (1fr, 1fr, 1.2fr),
      column-gutter: 2pt,
      cetz.canvas(length: u, { import cetz.draw: *; panel-a() }),
      cetz.canvas(length: u, { import cetz.draw: *; panel-b() }),
      cetz.canvas(length: u, { import cetz.draw: *; panel-c() }),
    ),
    {
      set text(size: 7pt)
      let sw(col, dash, th) = box(baseline: 1.5pt, line(length: 7mm, stroke: (paint: col, thickness: th, dash: dash)))
      grid(columns: 3, column-gutter: 8pt,
        [#sw(c-mult, none, 0.9pt) Multiplicative gain (radial)],
        [#sw(c-add, "dashed", 1pt) Additive gain (parallel)],
        [#sw(luma(110), "dashed", 0.8pt) before #sw(luma(110), none, 1.2pt) after])
    },
    )
    // CHANGED: 82% -> 72% (smaller figure)
    align(center, block(width: 72%, graphic))
  },
  caption: [*Conceptual geometry of shared gain and its removal in 2D neural space ($r_1, r_2$).* (a) Multiplicative gain moves responses radially (purple), along the ray from the origin through each stimulus mean $mu(s)$; additive gain shifts them along one common direction for all stimuli (teal). Shaded ellipses: resulting gain-driven noise; $Delta mu$: signal. (b) Neuron-specific division, $tilde(r)_(i t) = r_(i t) slash (1 + hat(k)_i hat(z)_t)$, rescales the whole response along the radial direction; because it also rescales the private noise $eta_(i t)$, the gain-driven cloud (dashed, before) becomes a larger, rounder cloud (solid, after). (c) Stimulus-dependent subtraction, $tilde(r)_(i t) = r_(i t) - hat(k)_i hat(z)_t hat(mu)_i (s_t)$, removes only the gain term along each stimulus's radial direction and leaves $eta_(i t)$ unchanged. Neither operation acts along the additive direction.],
) <fig-geometry>


*Linking gain mechanism to removal strategy.* Testing this requires removing shared gain accurately, which depends on how gain modulates V1 responses. If gain were additive, every stimulus would be shifted along the same vector, a neuron’s gain slope would not depend on the stimulus, and linear regression would remove it cleanly. If gain is multiplicative, each stimulus is scaled along its own mean: a neuron’s gain slope should rise with its firing rate for that stimulus, a multiplicative model should better predict unseen trials in cross-validation, and fixed-vector regression should leave a signal-aligned residual that preserves or even increases saturation.

*Simulation validation and testing saturation.* Because the true gain-free information of real V1 is unknown, a drop in $q$ alone cannot validate a correction; naive methods such as division can also distort private noise $eta_(i t)$ (@fig-geometry[b–c]) or shift $q$ even when no gain is present. We therefore simulated each recorded mouse with and without shared gain so the gain-free ground truth is known. A valid correction should recover the gain-free $I(N)$ curve with minimal error under V1-matched (Poisson-like) private noise, remain accurate under other noise regimes and a noisy $hat(g)_t$, and leave $q$ unchanged when $hat(g)_t$ is shuffled within condition and so carries no gain. Applying this validated correction to real V1 then directly tests our central question: if brain-wide gain drives saturation, removing it should substantially reduce $q$ and increase $I(N)$.


= Findings (F)

*Brain-wide shared gain aligns with V1’s dominant noise mode but is nearly orthogonal to the stimulus signal (@fig-sq1).* Across all 30 mice, PCA of V1’s within-condition noise covariance revealed a strongly dominant first noise mode ($e_1$) accounting for a median of 36% of total noise variance (@fig-sq1[a]). This leading mode closely aligned with each neuron’s linear sensitivity ($beta$) to the non-visual gain estimate $hat(g)_t$, achieving a median alignment of $|cos(e_1, beta)| = 0.94$, far above the within-condition shuffled baseline of 0.46 (@fig-sq1[b]). Despite dominating V1 noise variance, $e_1$ captured minimal stimulus-signal energy, indicating that brain-wide shared gain is geometrically nearly orthogonal to the signal direction (@fig-sq1[c]). #new[This is consistent with Rumyantsev et al. (2020) and identifies the dominant noise mode with brain-wide gain]—raising the question of whether and how it still drives information saturation.

#figure(
  placement: top,
  scope: "parent",
  align(center, image("fig1.png", width: 82%)),
  caption: [*V1’s dominant noise mode reflects brain-wide shared gain.* $Sigma$ is the covariance of V1 within-condition residuals (response minus its condition mean); $e_alpha$ and $lambda_alpha$ are its eigenvectors and eigenvalues. (a) Variance share $lambda_alpha slash "tr" Sigma$ of each mode; $e_1$ holds a median 36%. (b) Alignment $|cos(e_alpha, beta)|$, where $beta_i$ is each neuron's regression slope on $hat(g)_t$ estimated from non-visual units; dashed line and band: median and IQR of the $e_1$ alignment with $hat(g)_t$ shuffled within condition (median 0.46). $e_1$ exceeds its shuffled value in 28/30 mice (Wilcoxon signed-rank, $P = 5.7 times 10^(-6)$). (c) Variance share versus signal share $cos^2(e_alpha, Delta mu)$, where $Delta mu$ is the mean-response difference between adjacent directions; one point per mouse and mode ($e_1$ black, $e_2$–$e_15$ gray). (a, b) Lines: median over 30 mice; shading: interquartile range.],
) <fig-sq1>

*Naive gain corrections produce opposite effects on saturation (@fig-sq2[c]).* To test how shared gain affects saturation strength $q$, we first applied two standard baseline removals corresponding to additive and uniform-multiplicative assumptions: linear regression against $hat(g)_t$ and uniform division ($r_(i t) / hat(g)_t$). Applied to the exact same $hat(g)_t$ and V1 responses, the two methods shifted $q$ in opposite directions relative to the uncorrected baseline (median $q = 2.52 times 10^(-3)$). Additive regression _increased_ saturation in every mouse (median $q = 3.62 times 10^(-3)$, 30/30 mice), whereas uniform division _reduced_ saturation (median $q = 1.41 times 10^(-3)$, 27/30 mice). This divergence demonstrates that measuring gain’s true contribution requires first determining how gain acts on V1 neurons and validating how to remove it without bias.

#figure(
  placement: top,
  scope: "parent",
  // CHANGED: whole 4-panel grid centered and smaller (70% of the page width)
  align(center, block(width: 70%, grid(columns: (1fr, 1fr), column-gutter: 8pt, row-gutter: 6pt,
    grid.cell(colspan: 2, image("fig3.png", width: 100%)),
    block(width: 100%, { image("fig2.png", width: 100%); place(top + left, dx: 2pt, dy: 1pt, text(font: ("Arial", "Liberation Sans"), size: 9pt, weight: "bold")[c]) }),
    block(width: 100%, { image("fig4.png", width: 100%); place(top + left, dx: 2pt, dy: 1pt, text(font: ("Arial", "Liberation Sans"), size: 9pt, weight: "bold")[d]) }),
  ))),
  caption: [*V1 shared gain is neuron-specific and multiplicative, and stimulus-dependent subtraction removes it most accurately.* (a) Cross-validated $R^2$ (10-fold, condition-stratified) of five gain models (additive $beta_i$; multiplicative with $k_i = 1$, common $k$ or neuron-specific $k_i$; mixed $k_i + beta_i$); one line per mouse; black bars: medians; ×: medians with $hat(g)_t$ shuffled within condition. Neuron-specific $k_i$ exceeds additive $beta_i$ in 29/30 mice (Wilcoxon signed-rank, $P = 3.7 times 10^(-9)$). (b) Gain slope $b_i (s)$, the within-condition slope of $r_i$ on $hat(g)_t$, versus condition mean rate $mu_i (s)$, estimated from separate trial halves and binned by within-neuron quintile. Additive gain predicts a flat line ($b_i (s) = beta_i$), multiplicative gain a rising one ($b_i (s) = k_i mu_i (s)$). Black: real V1, mean ± s.e.m. over 30 mice ($rho(b, mu) > 0$ in 30/30, median 0.25); dashed: matched simulations with additive (orange) or multiplicative (purple) gain. (c) Saturation strength $q = 1 slash n_(1 slash 2)$ from the fit $1 slash I(N) = 1 slash (I_0 N) + q slash I_0$, for the original responses, additive regression and uniform division; one line per mouse ($n = 30$); black bars and numbers above: medians. Regression raised $q$ in 30/30 mice ($P = 1.9 times 10^(-9)$) and uniform division lowered it in 27/30 ($P = 1.2 times 10^(-4)$; Wilcoxon signed-rank vs. original). One mouse lies above the axis range ($q = 22.4$, 23.6, 25.6 $times 10^(-3) "neuron"^(-1)$) and is drawn as open circles at the top edge. (d) Information-recovery error, $1 - I_"corr" (N_max) slash I_"truth" (N_max)$, in matched simulations with known gain-free information (every method underestimates, so this is the relative shortfall); bars: median over 30 template mice (20 repetitions each); whiskers: interquartile range. Private noise was Gaussian, Poisson-like ($gamma = 1$, shaded; closest to V1's measured $gamma approx 1.22$) or fully multiplicative, with $hat(g)_t$ at its measured reliability; the last group uses a less reliable cross-area $hat(g)_t$ with Gaussian noise.],
) <fig-sq2>

*Shared gain modulates V1 neurons multiplicatively with neuron-specific coupling (@fig-sq2[a–b]).* Comparing 10-fold cross-validated $R^2$ across five candidate models showed that neuron-specific multiplicative modulation ($k_i$) best predicted unseen trial-to-trial variability (median $R^2 = 0.24$), outperforming the additive model ($beta_i$, $R^2 = 0.19$) as well as uniform ($k_i = 1$, $0.14$) and common ($k$, $0.15$) multiplicative models, while adding an extra additive term (mixed $k_i + beta_i$, $0.24$) #new[added only a negligible gain (median $Delta R^2 = 0.005$, although consistent across mice)] (@fig-sq2[a]). Consistent with this, split-half analysis showed that each neuron’s gain slope $b_i(s)$ scaled positively with its condition mean firing rate $mu_i(s)$ in 30/30 mice (median within-neuron $rho = 0.25$), closely tracking multiplicative simulations rather than the flat relationship predicted by additive gain (@fig-sq2[b]). #new[This heterogeneity matters for removal: in a linear-readout model, we proved, and formally verified in Lean 4, that a single global gain normalization can be optimal only if gain coupling is uniform across signal-carrying neurons, consistent with uniform division performing worst among the corrections (Appendix A4).]

*Stimulus-dependent subtraction minimizes information-recovery error in matched simulations (@fig-sq2[d]).* Because multiplicative modulation does not automatically guarantee that division is the optimal removal, we benchmarked uniform division, neuron-specific division, and stimulus-dependent subtraction against known gain-free ground truth #new[under three private-noise models and a less reliable gain estimate (four regimes).] Stimulus-dependent subtraction achieved the lowest information-recovery error in three of four regimes—most notably only 3% error under Poisson-like noise (the regime closest to real V1), compared with 9% for neuron-specific division and 13% for uniform division—and remained most robust under noisy cross-area $hat(g)_t$ estimates (19% vs. 25% and 39%). Because subtraction removes only the estimated gain term without rescaling private noise $eta_(i t)$, we selected it as our primary correction method. #new[This choice is also supported analytically: we proved that $bb(E)[d^gamma] - bb(E)[d^(gamma - 2)] <= (2 gamma - 3) sigma_d^2 + (gamma - 2)^2 kappa_3$ for all $gamma <= 2$ ($sigma_d^2$, $kappa_3$: variance and third central moment of the gain; the $gamma = 3 slash 2$ case is formally verified in Lean 4), so unless the gain is right-skewed the crossover lies at or above $gamma = 3 slash 2$, above the noise-scaling exponent measured in V1 ($gamma approx 1.22$); in simulations with noisy gain estimates, the criterion's verdicts in favor of subtraction were correct in at least 98% of runs at every reliability tested (Appendix A5).]

*Correcting brain-wide shared gain cuts V1 information saturation roughly in half (@fig-sq3).* Applying validated stimulus-dependent subtraction to real V1 populations substantially weakened information saturation. Across 30 mice, full-population linear Fisher information $I(N)$ increased by 43%, and the extrapolated half-saturation population size more than doubled from $n_(1 slash 2) approx 397$ to $848$ neurons (@fig-sq3[a]). At the individual-mouse level, saturation strength $q$ decreased in 26 of 30 mice, with the median $q$ falling by 53% from $2.52 times 10^(-3)$ to $1.18 times 10^(-3)$ (@fig-sq3[b]). Thus, brain-wide multiplicative gain accounts for roughly half of the information saturation measured in awake mouse V1, #new[while the remainder reflects sources that this correction does not remove.] The reduction is about half because the gain lies mostly along the mean response and, along the signal, most noise is independent across neurons and averages out; of the correlated signal-aligned noise that sets $q$, the gain makes up 47% (@fig-sq3[c]).

#figure(
  placement: top,
  scope: "parent",
  // CHANGED: panels a-b and c centered and slightly smaller (77% of the page width)
  align(center, block(width: 77%, stack(dir: ttb, spacing: 4pt, image("fig5.png", width: 100%), sq3c()))),
  caption: [*Shared-gain correction weakens V1 information saturation by about half.* (a) Linear Fisher information $I(N)$ before (gray) and after (green) stimulus-dependent subtraction; solid: median over the 23 mice recorded with $N >= 50$, shading: IQR; dashed: saturation model $I(N) = I_0 N slash (1 + q N)$ with $q$ the median over all 30 mice and $I_0$ fitted to the median curve at $N = 10$–50, extrapolated beyond the recorded range (shaded). Dots: $n_(1 slash 2) = 1 slash q$, 397 (95% bootstrap CI 260–1,005) → 848 (lower bound 461). (b) $q$ per mouse ($n = 30$); green: real $hat(g)_t$, 26/30 below the identity line (Wilcoxon signed-rank, $P = 2.6 times 10^(-7)$), median $2.52 → 1.18 times 10^(-3) "neuron"^(-1)$ (−53%); gray diamonds: the same subtraction with $hat(g)_t$ shuffled within condition (null, median $Delta q = +0.02 times 10^(-3)$); open markers: one mouse outside the axis range (original $q = 22.4 times 10^(-3)$). Full-population $I$ rose in 30/30 mice (median ×1.43). (c) Left: median $hat(g)$-driven displacement (±2 SD of $hat(g)_t$) at one stimulus, in the plane of the mean-response axis $hat(m)$ and the signal axis $hat(u)$; 93% of its variance lies along $hat(m)$, 7% along $hat(u)$. Middle: noise variance along $hat(u)$ at the full recorded $N$; 73% (95% CI 67–84%) is independent across neurons ($hat(u)^top Sigma_"diag" hat(u)$) and averages out as $N$ grows, 27% is correlated ($hat(u)^top (Sigma - Sigma_"diag") hat(u)$) and sets $q$. Right: subtraction removes 47% (95% CI 42–55%) of the correlated part (red); median $q$ falls 53% (95% CI 23–103%). Medians over 30 mice; CIs: bootstrap over mice.],
) <fig-sq3>

= Interpretation (I)

#new[Brain-wide shared gain contributes substantially to information saturation in mouse V1: it is V1's dominant noise mode, it modulates V1 neurons multiplicatively with neuron-specific coupling, and removing it with a simulation-validated correction roughly halves saturation strength ($q$: $2.52 times 10^(-3) arrow.r 1.18 times 10^(-3)$) and increases full-population information by 43%. The gain is nearly orthogonal to the stimulus signal yet still limits information because it scales stimulus-dependent mean responses, which places a small part of its variability along the signal direction (Section III); this also explains why additive regression, which cannot remove that part, increased $q$.]

#new[Four caveats qualify this answer. First, the evidence is correlational: $hat(g)_t$ is measured rather than manipulated and covaries with locomotion and arousal, so we cannot rule out that part of the reduction in $q$ reflects removing other state-linked shared inputs rather than gain itself. Second, stimulus-dependent subtraction uses stimulus-conditioned means, so it estimates the information a gain-free population would carry, not what a downstream reader without stimulus labels could decode; the label-free neuron-specific division nevertheless also lowered $q$ ($Delta q = -1.23 times 10^(-3)$, 25/30 mice). Third, $hat(g)_t$ is an imperfect proxy recorded outside V1, and an imperfect gain estimate leaves part of the gain-induced saturation in place (Appendix A6), so the 53% reduction is likely a lower bound on the gain's contribution; the saturation that remains (median $q = 1.18 times 10^(-3)$) shows that other signal-aligned noise also limits V1 coding. Finally, $n_(1 slash 2)$ values are extrapolations beyond the 35–113 V1 neurons recorded per mouse and should be read as relative, not absolute, population sizes.]

#heading(numbering: none)[References]
#set text(size: 8pt)   // CHANGED: 8.5pt -> 8pt (page budget)
#set par(leading: 0.45em)
- Kafashan, M., et al. (2021). Scaling of sensory information in large neural populations shows signatures of information-limiting correlations. _Nature Communications_, 12, 473.
- Kanitscheider, I., Coen-Cagli, R., & Pouget, A. (2015). Origin of information-limiting noise correlations. _PNAS_, 112(50), E6973–E6982.
- Rumyantsev, O. I., et al. (2020). Fundamental bounds on the fidelity of sensory cortical coding. _Nature_, 580, 100–105.
- Siegle, J. H., et al. (2021). Survey of spiking in the mouse visual system reveals functional hierarchy. _Nature_, 592, 86–92.

#new[
#heading(numbering: none)[Appendix A. Proofs and code]
All code, data summaries and proofs are in the project repository, #link("https://github.com/NellieLau/NDS-Final-Project")[github.com/NellieLau/NDS-Final-Project].
- *A1* Per-area saturation table (Methods): #link("https://github.com/NellieLau/NDS-Final-Project/blob/main/allen_bo11_k/results/saturation/table_B2.md")[`table_B2.md`].
- *A2* Single crossover $gamma^* in [1, 2]$ between subtraction and division (Methods): #link("https://github.com/NellieLau/NDS-Final-Project/blob/main/extended/lean_proofs/appendix_proofs.md")[`appendix_proofs.md`] §A2.
- *A3* The random-ordering intercept underestimates $epsilon$ (Methods): #link("https://github.com/NellieLau/NDS-Final-Project/blob/main/extended/lean_proofs/appendix_proofs.md")[`appendix_proofs.md`] §A3.
- *A4* One global gain normalization is optimal only under uniform coupling (@fig-sq2[a–b]), machine-checked in Lean 4: #link("https://github.com/NellieLau/NDS-Final-Project/blob/main/extended/lean_proofs/LeanProofs/GainNormalization.lean")[`GainNormalization.lean`].
- *A5* Skewness criterion (@fig-sq2[d]): #link("https://github.com/NellieLau/NDS-Final-Project/blob/main/extended/lean_proofs/skewness_criterion_proof.md")[`skewness_criterion_proof.md`]; $gamma = 3 slash 2$ case in Lean 4: #link("https://github.com/NellieLau/NDS-Final-Project/blob/main/extended/lean_proofs/LeanProofs/SkewCriterion.lean")[`SkewCriterion.lean`]; noisy-gain simulation: #link("https://github.com/NellieLau/NDS-Final-Project/blob/main/extended/lean_proofs/sim/noisy_criterion.py")[`noisy_criterion.py`].
- *A6* An imperfect gain estimate leaves a finite information ceiling (Interpretation): #link("https://github.com/NellieLau/NDS-Final-Project/blob/main/extended/lean_proofs/appendix_proofs.md")[`appendix_proofs.md`] §A6.
]
