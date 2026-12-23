# A linearly stable symmetry-breaking daughter branch at the lower edge of the Butterfly I.5.A stability window

**Moshe Barak** — 23 December 2026

*AI disclosure (plain): this result was produced in a multi-model AI
campaign managed and verified by Muse (Anthropic), with ChatGPT
(OpenAI), Gemini (Google) and Claude used for analysis, prediction and
cross-review. All numerical claims below were computed and re-checked
locally by the managing agent. The author takes responsibility for the
claims as stated.*

## Abstract

For the planar three-body problem with masses (1, 1, mu), the Butterfly
I.5.A periodic orbit (hristov-5 in the Hristov et al. catalog) is
linearly stable on a window of mu whose lower edge is
mu_c = 0.96196823071708908564 (upper edge mu ~ 1.06220168). We report a
planar, symmetry-breaking, **linearly stable daughter segment**
branching from the parent in a flat pitchfork at that lower edge. The
daughter is parametrized by an asymmetry offset a; along the computed
segment a = 0.0064..0.115 the mass follows
mu(a) = mu_c - 3.58e-9 a^2 (a deviation of at most 4.4e-11 from mu_c),
the period grows from T = 20.4773 to T = 20.6839, and the stability
margin 2 - s_+ (s_+ the larger reduced-monodromy stability index) is
positive throughout, rising from 7.29e-17 at a = 0.0064 to
5.3492659e-15 at a = 0.115. At small a the margin obeys
2 - s_+ ~ 1.79e-12 a^2, confirmed to 0.5% at a = 0.0064 with the ratio
tending to 1 as a -> 0 — the signature of a flat (degenerate)
pitchfork. The margin saturates at larger a but shows no peak or zero
crossing on the computed segment; the minimum pairwise distance falls
to dmin = 0.000229 at a = 0.115, so the segment is approaching a close
approach and its endpoint is left open. Re-integration of the stored
points at a = 0.04 and a = 0.11 at independent settings (384-bit,
order 56, theta = 0.035) reproduced the margins to relative
differences of 1.6e-30 and 2.0e-31 respectively.

We do **not** claim the mere existence of an asymmetric branch, nor the
generic idea of a stable daughter orbit (known in the spatial problem,
Ozgen 2026). The claim is the planar, linearly stable daughter segment
at this specific lower-edge pitchfork, with the scaling law above,
which we could not find in the published catalogs and continuations we
checked (Section 5).

## 1. Introduction

Equal-mass choreographies and their unequal-mass continuations have
been cataloged extensively (Suvakov–Dmitrasinovic 2013; Hristov et al.;
Li, Li & Liao 2021; Li, Jing & Liao 2018). The Butterfly family I.5.A
is a planar periodic orbit of word length 20 in the free-group
notation. For masses (1, 1, mu) it is linearly stable only inside a
window of mu; outside, a stability index crosses the critical value 2.
At the lower edge mu_c = 0.96196823071708908564 the crossing is
extremely flat: the daughter branch that bifurcates there stays within
|mu - mu_c| < 5e-11 over the whole segment we computed, which is why
it is invisible to mass-grid catalogs (typical grid 0.001) and to
symmetric-slice continuations (the daughter breaks the symmetry).

## 2. Setup

Masses (m1, m2, m3) = (1, 1, mu), planar motion, G = 1. We use the
standard symmetric initial-condition form, generalized by an asymmetry
offset a:

  positions:  (a-1, 0), (a+1, 0), (0, 0)
  velocities: (vx - s, (1+a) vy), (vx + s, (1-a) vy),
              (-2 vx / mu, -2 vy / mu)

so total momentum vanishes. At a = 0, s = 0 this reduces to the
symmetric parent; a != 0 breaks the exchange symmetry between the two
unit masses. Unknowns (vx, vy, s, T) are solved by Newton iteration at
**fixed** mu = mu(a) = mu_c - 3.58e-9 a^2. Free-mu Newton is not used:
mu is only weakly determined by the closure equations near the flat
pitchfork, and free-mu iteration wanders spuriously (we observed a
spurious offset of +3.56e-9 at a = 0.014 with a closure floor of
1.2e-15, versus closure 1.63e-21 at the mu(a) above; the quadratic law
was predicted independently by one of the campaign models and then
confirmed by this closure-floor test).

## 3. Numerical method

Orbits are integrated with a high-precision Taylor method (MPFR
arithmetic, 320-bit precision, order 50, step parameter theta = 0.04)
including the variational equations. Linear stability is read from the
reduced monodromy matrix: with stability indices s_+, s_- (traces of
the two reduced 2x2 blocks), the orbit is linearly stable iff
|s_+| < 2 and |s_-| < 2. Here s_- ~ -0.125584 throughout, so the
margin is 2 - s_+. Closure residuals |y(T) - y(0)| range from
1.18e-23 at a = 0.0064 to 1.45e-17 at a = 0.115 (the growth tracks the
shrinking dmin). The monodromy determinant is 1 to within 1e-17, as
required by symplecticity. Stored points at a = 0.04 and
a = 0.11 were re-integrated at independent settings (384-bit, order
56, theta = 0.035): closures and margins reproduced identically to all
printed digits (margin relative differences 1.6e-30 and 2.0e-31;
reproduce.json in the data archive).

This is numerical evidence at very high precision, not an
interval-arithmetic certificate.

## 4. Results

mu-fixed branch points (mu = mu_c - 3.58e-9 a^2):

| a      | margin 2-s_+   | ratio to 1.79e-12 a^2 | dmin     | closure  | T       |
|--------|----------------|------------------------|----------|----------|---------|
| 0.0064 | 7.294e-17      | 0.995                  | 0.003880 | 1.18e-23 | 20.4773 |
| 0.0096 | 1.627e-16      | 0.986                  | 0.003709 | 1.91e-22 | 20.4782 |
| 0.0128 | ~2.87e-16      | 0.977                  | -        | -        | -       |
| 0.02   | 6.704e-16      | 0.936                  | 0.003181 | 9.65e-21 | 20.4831 |
| 0.03   | 1.386e-15      | 0.860                  | 0.002711 | 7.27e-20 | 20.4910 |
| 0.04   | 2.188e-15      | 0.764                  | 0.002278 | 2.91e-19 | 20.5021 |
| 0.06   | 3.524e-15      | 0.547                  | 0.001524 | 1.83e-18 | 20.5337 |
| 0.09   | 4.216e-15      | 0.291                  | 0.000676 | 8.52e-18 | 20.6043 |
| 0.105  | 4.634e-15      | 0.235                  | 0.000380 | 1.27e-17 | 20.6499 |
| 0.11   | 4.9330789e-15  | 0.228                  | 0.000300 | 1.38e-17 | 20.6665 |
| 0.115  | 5.3492659e-15  | 0.226                  | 0.000229 | 1.45e-17 | 20.6839 |

Reading: (i) small-a scaling margin ~ 1.79e-12 a^2 with ratio -> 1 as
a -> 0 (0.977, 0.986, 0.995 at a = 0.0128, 0.0096, 0.0064): clean flat
pitchfork asymptotics. (ii) The margin keeps rising to a = 0.115
(+8.4% from a = 0.11) but saturates relative to a^2; no peak or
crossing on the segment. (iii) dmin falls roughly linearly; a naive
extrapolation reaches zero near a ~ 0.13, so the segment likely ends
in a close approach/collision or a fold shortly beyond the computed
range; we do not claim the endpoint. (iv) The parent's upper stability
edge, for context, is mu ~ 1.06220168 (s_+ - 2 = -4.746e-8 at
mu = 1.06220163, +9.512e-5 at mu = 1.0623).

Full-precision initial conditions (vx, vy, s, T, mu) for every table
row are in the accompanying data file branch_mu_fixed.json (and
branch_down.json for a = 0.0064, 0.0096).

## 5. Relation to prior work

- threebodyorbits Butterfly I page: 19 orbits, all equal masses, 15
  stable (Suvakov–Dmitrasinovic 2013); no unequal-mass member or
  annotation for this daughter.
- Li, Li & Liao (2021): word length 10 catalog (Moth-I
  bABabaBAba) on a 0.001 mass grid — absent by scope (this orbit is
  word length 20; the mu window is ~1e-11 wide).
- Li, Jing & Liao (2018): discrete m3 set, symmetric slice — absent by
  scope (daughter is asymmetric).
- Ozgen (2026): 17 **spatial** stable daughter orbits — different
  setting; we claim nothing about the generic stable-daughter idea.
- Brake-orbit paper (arXiv:2612.31057, Dec 2026): all brake orbits;
  stable cases at mass ratios 2:3:4, 1:2:2 and integer masses 1..10
  collinear; no Butterfly / mu ~ 0.962 content — absent by scope.
- Fresh arXiv/Zenodo re-scan on 2026-12-23 (including the string
  "0.961968") surfaced only known, spatial, or restricted-problem work;
  nothing describing this daughter.

Residual risk: an unindexed or Galan-style continuation could in
principle contain this branch; the claim is scoped accordingly.

## 6. Limitations

Numerical, not interval-certified. The margin, while positive and
scaling cleanly, is tiny in absolute terms (<= 5e-15), a direct
consequence of the flat pitchfork; this is a statement about the
linearized dynamics, not about practical stability over long times.
The segment endpoint beyond a = 0.115 is open. mu(a) is
used as a fixed quadratic law; higher-order corrections to mu(a) are
below the closure floors we can resolve and are not claimed.

## 7. Data and code availability

GitHub: [REPO PENDING] — integration code (taylor_mpfr), branch
scripts, branch_mu_fixed.json / branch_down.json with full-precision
initial conditions, and the reproduction script with its output.
Zenodo: [DOI PENDING].

## References (to finalize)
- Suvakov, M. & Dmitrasinovic, V. (2013). Three classes of Newtonian
  three-body planar periodic orbits. Phys. Rev. Lett. 110, 114301.
- Hristov, I. et al. Catalog of planar periodic three-body orbits
  (hristov-5 = I.5.A).
- Li, X., Li, Y. & Liao, S. (2021). [unequal-mass catalog]
- Li, X., Jing, Y. & Liao, S. (2018). [symmetric slice]
- Ozgen (2026). [17 spatial stable daughters]
- Brake orbits, arXiv:2612.31057.
