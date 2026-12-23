"""Independent-settings reproduction: stored branch points re-integrated
at prec384/order56/theta0.035 (vs original stability prec320/order50/0.04).
Closure + reduced monodromy margin compared to stored values."""
import sys, os, json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "family4"))
import mpmath as mp
from hp import *
mp.mp.dps = 80
HERE = os.path.dirname(os.path.abspath(__file__))
recs = {r["a"]: r for r in json.load(open(os.path.join(HERE, "branch_mu_fixed.json")))}
out = []
for arg in sys.argv[1:]:
    r = recs[arg]; a = mp.mpf(r["a"]); mu = mp.mpf(r["mu"])
    vx, vy, s, T = (mp.mpf(r[k]) for k in ("vx","vy","s","T"))
    y0 = [mp.mpf(v) for v in [a-1,0,a+1,0,0,0,vx-s,(1+a)*vy,vx+s,(1-a)*vy,-2*vx/mu,-2*vy/mu]]
    t0=time.time()
    res = integrate(mu, T, y0, cols=(), prec=384, order=56, theta="0.035")
    F = [res['yT'][i]-y0[i] for i in range(12)]
    nF = mp.sqrt(sum(x*x for x in F))
    M, res2, resid, B4 = reduced_monodromy(y0, mu, T=T, prec=384, order=56, theta="0.035")
    si = stability_indices(M)
    margin = 2-si['s_plus']; stored = mp.mpf(r["two_minus_splus"])
    rec = dict(a=arg, closure_repro=mp.nstr(nF,20), closure_stored=r["closure"],
               margin_repro=mp.nstr(margin,30), margin_stored=r["two_minus_splus"],
               margin_rel_diff=mp.nstr(abs(margin-stored)/stored,10),
               s_minus_repro=mp.nstr(si['s_minus'],20), dmin=res['dmin'],
               secs=round(time.time()-t0,1))
    print(json.dumps(rec), flush=True); out.append(rec)
json.dump(out, open(os.path.join(HERE,"reproduce.json"),"w"), indent=1)
print("REPRODUCE ALL DONE", flush=True)
