"""Generate the golden values used by the R tests from the Python package (validated against Stata/Mata)."""
import sys, json, itertools
sys.path.insert(0, "/mnt/user-data/outputs/xtgls2-python/src")
sys.path.insert(0, "/mnt/user-data/outputs/xtgls2-python/tests")
import numpy as np
import pandas as pd
import xtgls2
from helpers import make_panel

out_dir = "/mnt/user-data/outputs/xtgls2-r"
A = make_panel(21, N=80, T=5, kind="bal")
B = make_panel(22, N=100, T=6, kind="holes", calgap=True)
for name, d in (("sim_balanced", A), ("sim_unbalanced", B)):
    d.to_csv(f"{out_dir}/inst/extdata/{name}.csv", index=False)
DATA = {"sim_balanced": A, "sim_unbalanced": B}

cases = []
def add(ds, **kw):
    cases.append((ds, kw))
for ds in DATA:
    for model in ("pgls", "regls", "fegls", "fdgls"):
        add(ds, model=model, cov="unstructured", robust=True)
        add(ds, model=model, cov="ar1", robust=True)
        add(ds, model=model, cov="ar1", robust=False)
    add(ds, model="pgls", cov="unstructured", robust=False)
    add(ds, model="pgls", cov="unstructured", igls=True, robust=True)
    add(ds, model="fegls", cov="unstructured", igls=True, robust=True)
    add(ds, model="regls", cov="ar1", lamest="bl", robust=True)
    add(ds, model="regls", cov="ar1", igls=True, robust=True)
    add(ds, model="fegls", cov="ar1", nmk=True, robust=True)
    add(ds, model="pgls", cov="ar1", nmk=True, robust=False)
    add(ds, model="pgls", cov="unstructured", nmk=True, robust=False)
    add(ds, model="fdgls", cov="ar1", lam=0.3, robust=True)
    add(ds, model="pgls", cov="ar1", lamcap=0.2, robust=True)
    add(ds, model="pgls", cov="unstructured", cluster="grp")
    add(ds, model="pgls", cov="unstructured", aweight="wgt", robust=True)
    add(ds, model="fegls", cov="ar1", aweight="wgt", robust=True)
    add(ds, model="pgls", cov="unstructured", pweight="wgt")
    add(ds, model="regls", cov="unstructured", formula="y ~ k + w + factor(ind)", robust=True)
    add(ds, model="fegls", cov="ar1", formula="y ~ L(k) + w", robust=True)
    add(ds, model="fdgls", cov="unstructured", formula="y ~ L(k) + w", robust=True)

def py_formula(f):
    return f.replace("factor(ind)", "i.ind").replace("L(k)", "L.k")

def rname(n):
    return {"const": "(Intercept)", "L.k": "L(k)"}.get(n, n.replace("2.ind", "factor(ind)2").replace("3.ind", "factor(ind)3")
            .replace("4.ind", "factor(ind)4").replace("5.ind", "factor(ind)5").replace("6.ind", "factor(ind)6").replace("7.ind", "factor(ind)7"))

rows = []
for cid, (ds, kw) in enumerate(cases, 1):
    kw = dict(kw)
    formula = kw.pop("formula", "y ~ k + w")
    pk = {k: v for k, v in kw.items()}
    spec = ("y " + py_formula(formula).split("~")[1].replace("+", " ")).split()
    arg = ";".join([f"formula={formula}"] + [f"{k}={v}" for k, v in kw.items()])
    try:
        res = xtgls2.xtgls2(" ".join(spec), DATA[ds], ivar="id", tvar="year", **pk)
    except xtgls2.XTGLS2Error as e:           # the R package must fail in the same way
        rows.append((cid, ds, arg, "error", "message", str(e)))
        continue
    for n in res.params.index:
        rows.append((cid, ds, arg, "coef", rname(n), res.params[n]))
        rows.append((cid, ds, arg, "se", rname(n), res.bse[n]))
    sc = dict(nobs=res.nobs, n_groups=res.n_groups, n_periods=res.n_periods, chi2=res.chi2, df_m=res.df_model,
              lambda_=res.lam, sigma_e=res.sigma_e, sigma_u=res.sigma_u, iterations=res.iterations,
              r2_within=res.rsquared_within, r2_between=res.rsquared_between, r2_overall=res.rsquared, loglik=res.loglik,
              df_resid=res.df_resid, n_clusters=res.n_clusters)
    for k, v in sc.items():
        rows.append((cid, ds, arg, "scalar", k.rstrip("_"), float(v)))
g = pd.DataFrame(rows, columns=["case", "dataset", "args", "item", "name", "value"])
g.to_csv(f"{out_dir}/tests/testthat/golden.csv", index=False)
print(len(cases), "cases;", len(g), "rows")
