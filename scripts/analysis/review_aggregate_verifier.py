#!/usr/bin/env python3
"""Verify supplied aggregate tables; no original regression or permutation rerun."""
from pathlib import Path
import csv,math,json
R=Path(__file__).resolve().parent.parent
D=R/"data"
def read(name):
    with (D/name).open(newline="",encoding="utf-8") as f:return list(csv.DictReader(f))
def check(v,msg):
    if not v:raise ValueError(msg)
sl=read("bhl_slopes.csv")+read("baseflor_slopes.csv")
nt=read("null_tests.csv");om=read("baseflor_omission.csv");fig=read("Fig3_source_data.csv")
check(len(sl)==600 and len(nt)==60 and len(om)==30 and len(fig)==16,"Row counts")
hues=("white","yellow_orange","red_pink","blue_purple")
components=("total","genus_mass","within_genus","range_affinity_within_genus","strict_residual")
key=lambda r:tuple(r[x] for x in ("cohort","spec","source","component","hue"))
d={key(r):r for r in sl};check(len(d)==len(sl),"Duplicate coefficient keys")
groups=sorted({k[:3] for k in d});errs=[];n=0
for g in groups:
    for h in hues:
        t,b,w,a,e=[float(d[g+(c,h)]["beta"]) for c in components]
        errs.extend([abs(t-b-w),abs(w-a-e)]);n+=2
    for c in components:
        errs.append(abs(sum(float(d[g+(c,h)]["beta"]) for h in hues)));n+=1
check(n==390 and max(errs)<1e-9,"Composition closure")
fam=sorted({(r["cohort"],r["spec"]) for r in nt});p_err=[];null_err=[]
for k in fam:
    a=sorted([r for r in nt if (r["cohort"],r["spec"])==k],key=lambda r:float(r["p"]))
    check(len(a)==4,"Holm family size")
    prev=0
    for i,x in enumerate(a):
        prev=min(1,max(prev,float(x["p"])*(4-i)))
        p_err.append(abs(prev-float(x["holm4"])))
        if x["test"]=="white":
            g=(x["cohort"],x["spec"],x["source"])
            t=float(d[g+("total","white")]["beta"]);e=float(d[g+("strict_residual","white")]["beta"])
            null_err.extend([abs(t-float(x["observed"])),abs(e-float(x["excess"])),abs(t-e-float(x["null_expected"]))])
check(max(p_err)<1e-12 and max(null_err)<1e-9,"Null reconciliation")
err=[]
for x in fig:
    c="explicit_perianth_20" if x["cohort"]=="BHL" else "baseflor_north_20"
    r=d[(c,"within500",x["source"],x["component"],"white")]
    for f in ("beta","low","high"):
        v=float(r[f]);err.extend([abs(v-float(x[f+"_sd"])),abs(v*math.log(2)/float(x["rain_sd"])-float(x[f+"_doubling"]))])
check(len(err)==96 and max(err)<1e-9,"Primary figure data")
o={(r["omitted_zone"],r["source"],r["component"]):float(r["beta"]) for r in om};oe=[]
for z in ("0","2","4"):
    for s in ("photo","external"):
        t,b,w,a,e=[o[(z,s,c)] for c in components];oe.extend([abs(t-b-w),abs(w-a-e)])
check(max(oe)<1e-9,"Omission closure")
print(json.dumps({"slopes":len(sl),"null_tests":len(nt),"omission_rows":len(om),
                  "closure_checks":n,"closure_max":max(errs),"holm_checks":len(p_err),
                  "holm_max":max(p_err),"null_checks":len(null_err),"null_max":max(null_err),
                  "figure_checks":len(err),"figure_max":max(err),"omission_checks":len(oe),
                  "omission_max":max(oe)},allow_nan=False))
