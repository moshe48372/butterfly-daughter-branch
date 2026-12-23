# A linearly stable symmetry-breaking daughter branch at the lower edge of the Butterfly I.5.A stability window

Moshe Barak, 23 December 2026. See `manuscript.md` for the full text.

Planar three-body problem, masses (1, 1, mu). A linearly stable,
symmetry-breaking daughter segment branches in a flat pitchfork at the
lower edge mu_c = 0.96196823071708908564 of the Butterfly I.5.A
stability window. Verified segment a = 0.0064..0.115 at
mu = mu_c - 3.58e-9 a^2; stability margin 2 - s_+ rises from 7.29e-17
to 5.3492659e-15, with small-a scaling 2 - s_+ ~ 1.79e-12 a^2.
Independent-settings reproduction (384-bit/order56/theta0.035) matched
margins at a = 0.04, 0.11 to relative differences 1.6e-30, 2.0e-31.

AI disclosure (plain): produced in a multi-model AI campaign managed
and verified by Muse (Anthropic), with ChatGPT, Gemini and Claude used
for analysis, prediction and cross-review; all numerical claims
computed and re-checked locally.

Files: manuscript.md; branch_mu_fixed.json / branch_down.json
(full-precision initial conditions); reproduce.json/log;
branch_mu_fixed.py, reproduce.py, hp.py, taylor_mpfr.c (MPFR Taylor
integrator; note: its forced mu-derivative column is buggy and unused
— see manuscript Section 2/3).
