"""Daughter branch via mu-FIXED polish (free-mu Newton wanders: mu weakly
determined). mu(a) = muc - 3.58e-9*a^2 (GPT prediction, tested by closure
floor). Usage: branch_mu_fixed.py a1 a2 ...  (stepping, seed chained;
stability at each a). Saves branch_mu_fixed.json incrementally.
Newton prec256/order44/theta0.045; stability prec320/order50/theta0.04.
"""
import sys, os, json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "family4"))
import mpmath as mp
from hp import *
mp.mp.dps = 80
HERE = os.path.dirname(os.path.abspath(__file__))
MUC = mp.mpf("0.96196823071708908564")
out = []
if os.path.exists(os.path.join(HERE, "branch_mu_fixed.json")):
    out = json.load(open(os.path.join(HERE, "branch_mu_fixed.json")))
seed = json.load(open(os.path.join(HERE, "..", "family4", "daughter_refined.json")))
hist = [(mp.mpf(seed["a"]), [mp.mpf(seed[k]) for k in ("vx", "vy", "s", "T")])]
for r in sorted(out, key=lambda r: mp.mpf(r["a"])):
    hist.append((mp.mpf(r["a"]), [mp.mpf(r[k]) for k in ("vx", "vy", "s", "T")]))
p = list(hist[-1][1])

def y0_of(a, p, mu):
    vx, vy, s, T = p
    return [mp.mpf(v) for v in [a-1, 0, a+1, 0, 0, 0,
            vx-s, (1+a)*vy, vx+s, (1-a)*vy, -2*vx/mu, -2*vy/mu]]

for arg in sys.argv[1:]:
    a = mp.mpf(arg); mu = MUC - mp.mpf("3.58e-9")*a*a; t0 = time.time()
    seedp = list(p)
    if len(hist) >= 2:
        (a1, p1), (a0, p0) = hist[-1], hist[-2]
        f = (a-a1)/(a1-a0)
        seedp = [p1[i] + f*(p1[i]-p0[i]) for i in range(4)]
    p = seedp; prevF = None; nF = None
    for it in range(7):
        vx, vy, s, T = p; y0 = y0_of(a, p, mu)
        z = mp.mpf(0); o = mp.mpf(1)
        cols = [[z]*6+[o, z, o, z, -2/mu, z],
                [z]*6+[z, 1+a, z, 1-a, z, -2/mu],
                [z]*6+[-o, z, o, z, z, z]]
        res = integrate(mu, T, y0, cols=cols, prec=256, order=44, theta="0.045")
        F = [res['yT'][i]-y0[i] for i in range(12)]
        nF = mp.sqrt(sum(x*x for x in F))
        print(f"[a={arg}] it{it} |F|={mp.nstr(nF,8)} dmin={res['dmin']:.5f}", flush=True)
        if nF < mp.mpf(10)**(-24):
            break
        if prevF is not None and it >= 2 and nF > prevF*mp.mpf("0.5"):
            print("  plateau stop", flush=True); break
        prevF = nF
        J = mp.matrix(12, 4)
        for c in range(3):
            for i in range(12):
                J[i, c] = res['colsT'][c][i] - cols[c][i]
        fT = rhs(res['yT'], mu)
        for i in range(12):
            J[i, 3] = fT[i]
        Fv = mp.matrix(12, 1)
        for i in range(12):
            Fv[i] = F[i]
        dp = -((J.T*J)**-1)*(J.T*Fv)
        for i in range(4):
            p[i] += dp[i]
    hist.append((a, list(p)))
    vx, vy, s, T = p; y0 = y0_of(a, p, mu)
    M, res, resid, B4 = reduced_monodromy(y0, mu, T=T, prec=320, order=50, theta="0.04")
    si = stability_indices(M)
    rec = dict(a=str(a), mu=mp.nstr(mu, 70), mu_minus_muc=mp.nstr(mu-MUC, 20),
               vx=mp.nstr(vx, 70), vy=mp.nstr(vy, 70), s=mp.nstr(s, 70), T=mp.nstr(T, 70),
               closure=mp.nstr(nF, 20), dmin=res['dmin'],
               s_plus=mp.nstr(si['s_plus'], 70), two_minus_splus=mp.nstr(2-si['s_plus'], 30),
               gpt_margin_pred=mp.nstr(mp.mpf("1.79e-12")*a*a, 10),
               s_minus=mp.nstr(si['s_minus'], 50), det=mp.nstr(si['det'], 30),
               red_resid=mp.nstr(resid, 15), secs=round(time.time()-t0, 1))
    print(f"[a={arg}] DONE closure={rec['closure']} 2-s+={rec['two_minus_splus']} "
          f"(GPT pred {rec['gpt_margin_pred']}) s-={mp.nstr(si['s_minus'],12)} {rec['secs']}s", flush=True)
    out = [r for r in out if r["a"] != str(a)] + [rec]
    json.dump(out, open(os.path.join(HERE, "branch_mu_fixed.json"), "w"), indent=1)
print("ALL DONE")
