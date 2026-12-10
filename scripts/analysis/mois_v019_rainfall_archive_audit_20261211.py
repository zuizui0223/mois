#!/usr/bin/env python3
"""Byte-verify existing completed rainfall outputs; no refitting."""
import csv, hashlib, io, json, math
from pathlib import Path
from zipfile import ZipFile
import sys
ROOT=Path("results/source_receipts")
SPEC={
 "bhl":("mois_bhl_local_moisture_partition_20261211_log_receipt.json",480,48),
 "baseflor":("mois_baseflor_local_moisture_partition_20261211_log_receipt.json",120,12),
}
HUES=("white","yellow_orange","red_pink","blue_purple")
COMP=("total","genus_mass","within_genus","range_affinity_within_genus","strict_residual")
def sha(x):return hashlib.sha256(x).hexdigest()
def check(x,msg):
    if not x: raise ValueError(msg)
def rows(b):
    return list(csv.DictReader(io.StringIO(b.decode("utf-8"))))
def compare_csv_to_log(csvrows, logged, keys):
    d={tuple(str(r[k]) for k in keys):r for r in csvrows}
    check(len(d)==len(csvrows),"Duplicate CSV keys")
    n=0;maxerr=0.
    for r in logged:
        q=d[tuple(str(r[k]) for k in keys)]
        for k,v in r.items():
            if v is None: continue
            if isinstance(v,(float,int)) and not isinstance(v,bool):
                z=abs(float(q[k])-float(v));maxerr=max(maxerr,z);check(z<1e-10,"Numeric mismatch "+k)
            else:check(q[k]==str(v),"String mismatch "+k)
            n+=1
    return n,maxerr
def one(tag,indir):
    fn,nsl,nt=SPEC[tag];log=json.loads((ROOT/fn).read_text())
    zpath=indir/(tag+".zip")
    raw=zpath.read_bytes()
    check(sha(raw)==log["artifact"]["sha256"] and len(raw)==log["artifact"]["size"],"Outer ZIP mismatch")
    with ZipFile(io.BytesIO(raw)) as z:
        check(z.testzip() is None,"CRC")
        contents={}
        for name in ["receipt.json",*log["receipt"]["files_sha256"]]:
            found=[f for f in z.namelist() if f.rsplit("/",1)[-1]==name]
            check(len(found)==1,"Member missing/duplicated "+name)
            contents[name]=z.read(found[0])
        check(json.loads(contents["receipt.json"])==log["receipt"],"Receipt differs")
        for k,v in log["receipt"]["files_sha256"].items():check(sha(contents[k])==v,"CSV digest mismatch "+k)
    sl=rows(contents["slopes.csv"]);tests=rows(contents["null_tests.csv"])
    check(len(sl)==nsl and len(tests)==nt,"Row count")
    n,e=compare_csv_to_log(sl,log["white_slopes"] if tag=="bhl" else log["slopes"],("cohort","spec","source","component","hue"))
    m,f=compare_csv_to_log(tests,log["null_tests"],("cohort","spec","source","test"))
    if tag=="baseflor":
        o=rows(contents["omission_white.csv"]);check(len(o)==30,"Omission count")
        oo,oe=compare_csv_to_log(o,log["omission_white"],("omitted_zone","source","component","hue"))
        n+=oo;e=max(e,oe)
    d={(r["cohort"],r["spec"],r["source"],r["component"],r["hue"]):float(r["beta"]) for r in sl}
    check(len(d)==len(sl),"Duplicated slope key")
    groups=sorted({k[:3] for k in d})
    er=0.;count=0
    for g in groups:
        for hue in HUES:
            t,gm,w,ra,res=[d[g+(co,hue)] for co in COMP]
            er=max(er,abs(t-gm-w),abs(w-ra-res));count+=2
        for co in COMP:
            er=max(er,abs(sum(d[g+(co,h)] for h in HUES)));count+=1
    check(er<1e-9,"Additive or colour closure")
    # Verify primary figure data from the archived CSV, not from log values.
    ckey="explicit_perianth_20" if tag=="bhl" else "baseflor_north_20"
    sd=(next(x for x in log["receipt"]["cohorts"] if x["cohort"]==ckey)["rain_sd"] if tag=="bhl" else log["receipt"]["meta"]["rain_sd"])
    fig=rows(Path("figures/mois_moisture_partition_20261211/Fig3_source_data.csv").read_bytes())
    lookup={(r["cohort"],r["spec"],r["source"],r["component"],r["hue"]):r for r in sl}
    ferr=0;fcount=0
    for r in fig:
        if r["cohort"]!=("BHL" if tag=="bhl" else "Baseflor"):continue
        q=lookup[(ckey,"within500",r["source"],r["component"],"white")]
        for field in ("beta","low","high"):
            v=float(q[field])
            for suffix,ex in (("sd",v),("doubling",v*math.log(2)/sd)):
                ferr=max(ferr,abs(float(r[field+"_"+suffix])-ex));fcount+=1
    check(fcount==48 and ferr<1e-10,"Figure reconciliation")
    result={"cohort":tag,"artifact":log["artifact"],"members":log["receipt"]["files_sha256"],"slopes":len(sl),"tests":len(tests),"log_value_checks":n+m,"log_max_error":max(e,f),"closure_checks":count,"closure_max_error":er,"figure_checks":fcount,"figure_max_error":ferr}
    print("MOIS_AUDIT_VERIFIED",json.dumps(result,allow_nan=False),flush=True)
    # Print all full-precision slope records in bounded batches, including the
    # 360 BHL non-white records absent from the earlier log receipt.
    for i in range(0,len(sl),40):print("MOIS_AUDIT_SLOPES",json.dumps({"cohort":tag,"rows":sl[i:i+40]},allow_nan=False),flush=True)
    out=Path("verified_rainfall")/tag
    out.mkdir(parents=True,exist_ok=False)
    for k,v in contents.items():(out/k).write_bytes(v)
    return result
if __name__=="__main__":
    results=[one(tag,Path(sys.argv[1])) for tag in SPEC]
    Path("verified_rainfall/audit.json").write_text(json.dumps(results,indent=2)+"\n")
    print("MOIS_RAINFALL_ARCHIVE_AUDIT_COMPLETE",json.dumps(results),flush=True)
