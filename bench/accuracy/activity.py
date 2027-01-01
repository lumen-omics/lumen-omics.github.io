"""activity.py INPUT.h5ad [BROWSER.json]: pathway and factor scores against decoupler, in Python and, with the second file, from the browser worker."""
import json, sys, time, pathlib
import anndata as ad, decoupler as dc, numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parents[2])); import lumen as lm

a = ad.read_h5ad(sys.argv[1]); a = a[:, np.asarray((a.X > 0).sum(0)).ravel() > 0].copy(); out = []
web = json.load(open(sys.argv[2])) if len(sys.argv) > 2 else None
for name, method in (("progeny", "mlm"), ("collectri", "ulm"), ("progeny", "ulm")):
    net = lm.activity.network(name); t = time.perf_counter(); s = lm.activity.activity(a, name, method=method); ours = time.perf_counter() - t
    t = time.perf_counter(); getattr(dc.mt, method)(a, net, tmin=5); theirs = time.perf_counter() - t
    r = a.obsm[f"score_{method}"]; both = [c for c in r.columns if c in s]
    row = dict(network=name, method=method, cells=a.n_obs, genes=a.n_vars, sources=len(both), sources_lumen=s.shape[1], sources_decoupler=r.shape[1],
               largest_difference=float(np.abs(s[both].to_numpy() - r[both].to_numpy()).max()), largest_value=float(np.abs(r.to_numpy()).max()), lumen_s=round(ours, 3), decoupler_s=round(theirs, 3))
    if web and method == {"progeny": "mlm", "collectri": "ulm"}[name]:
        c = [x for x in s if f"{x} activity" in web]; row["browser_sources"] = len(c); row["browser_largest_difference_to_python"] = float(max(np.abs(s[x].to_numpy() - np.array(web[f"{x} activity"])).max() for x in c))
    out.append(row)
print(json.dumps(dict(decoupler=dc.__version__, data=pathlib.Path(sys.argv[1]).name, results=out), indent=1))
