#!/usr/bin/env python3
"""Reconstruct, serialize, and replay exact matched rainfall model inputs.

Preparation uses the original verified source loaders. Replay uses only the
serialized derived inputs and an extracted original numerical kernel, in a
separate process. No species-level inputs are uploaded by this workflow.
"""
from pathlib import Path
import argparse,hashlib,importlib.util,json,math,sys
import numpy as np
import pandas as pd
from scipy import sparse

ROOT=Path("results/source_receipts")
V=Path("results/mois_rainfall_partition_verified_20261211")
BHL=ROOT/"mois_bhl_local_moisture_partition_20261211_log_receipt.json"
BASE=ROOT/"mois_baseflor_local_moisture_partition_20261211_log_receipt.json"
BHL_CODE=Path("scripts/analysis/mois_bhl_local_moisture_partition_20261211.py")
BASE_CODE=Path("scripts/analysis/mois_baseflor_local_moisture_partition_20261211.py")
COHORTS=("explicit_perianth","include_generic_flower","baseflor_north")
COLS=("genus","photo","external")
GRID=("grid_x","grid_y","zone")
SLOPE_KEYS=("cohort","spec","source","component","hue")
TEST_KEYS=("cohort","spec","source","test")
OM_KEYS=("omitted_zone","source","component","hue")
PALETTE=("white","yellow_orange","red_pink","blue_purple")

def check(ok,msg):
    if not bool(ok):raise ValueError(msg)

def sha(p):
    return hashlib.file_digest(open(p,"rb"),"sha256").hexdigest()

def load(p):return json.loads(p.read_text())
def dump(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+"\n")

def write_kernel(path):
    src=BHL_CODE.read_text()
    k=src[src.index("SEED="):src.index("def main(")]
    bs=BASE_CODE.read_text()
    om=bs[bs.index("def omission("):bs.index("def main(")]
    pre="""# Original numerical functions extracted without source-loader imports.
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import t
PALETTE=("white","yellow_orange","red_pink","blue_purple")
ZONES=(0,2,4)
def assert_ok(ok,message):
    if not bool(ok):
        raise ValueError(message)

"""
    path.write_text(pre+k+"\n"+om)

def membership(s,p,coords):
    q=p.loc[p.specieskey.isin(s.key)]
    ix=pd.MultiIndex.from_frame(coords[["grid_x","grid_y"]])
    ii=ix.get_indexer(pd.MultiIndex.from_frame(q[["grid_x","grid_y"]]))
    jj=pd.Index(s.key).get_indexer(q.specieskey)
    check((ii>=0).all() and (jj>=0).all(),"Membership indexing")
    M=sparse.csr_matrix((np.ones(len(q)),(ii,jj)),shape=(len(coords),len(s)))
    check(M.nnz==len(q),"Duplicate incidence")
    return M

def record_matrix(out,name,s,M):
    check(s.key.is_unique and s.key.is_monotonic_increasing,"Key order")
    check(M.shape==(18577,len(s)) and M.has_canonical_format and np.all(M.data==1),"Matrix canonical")
    labels=s[list(COLS)].to_numpy(dtype=str)
    check(labels.shape==(len(s),3) and np.isin(labels[:,1:],PALETTE).all(),"Label frame")
    check((np.asarray(M.sum(axis=0)).ravel()>0).all(),"Empty species footprint")
    sparse.save_npz(out/(name+"_membership.npz"),M,compressed=True)
    np.savez_compressed(out/(name+"_labels.npz"),labels=labels)
    # No per-key values are logged or uploaded. The order is inherited from
    # the original exact-key sorting; the digest permits future local checks.
    ordered_key_sha=hashlib.sha256("\n".join(s.key.astype(str)).encode()).hexdigest()
    return dict(keys=len(s),incidences=int(M.nnz),matrix_shape=list(M.shape),
                genera=int(s.genus.nunique()),key_order_sha256=ordered_key_sha,
                nonempty_cells=int((np.asarray(M.sum(axis=1)).ravel()>0).sum()),
                paired_agreement=int((labels[:,1]==labels[:,2]).sum()),
                margins={n:{h:int((labels[:,j]==h).sum()) for h in PALETTE}
                         for j,n in [(1,"photo"),(2,"external")]})

def prepare(src,out):
    from scripts.analysis.mois_bhl_local_moisture_partition_20261211 import (
        OLD,RECEIPT_SHA,BHL_SHA,PHOTO,source_data,external_sets,env_grid,
        load_signed,GEO_SHA,GEO_CSV,
    )
    from scripts.analysis.mois_baseflor_local_moisture_partition_20261211 import qualify
    check(not out.exists(),"Refuse overwrite")
    out.mkdir(parents=True)
    check(sha(OLD/"receipt.json")==RECEIPT_SHA,"Prior BHL receipt")
    old=load(OLD/"receipt.json")
    for fn,h in old["output_sha256"].items():check(sha(OLD/fn)==h,"Prior member drift")
    check(sha(src/"BHL.csv.gz")==BHL_SHA,"BHL digest")
    e=pd.read_csv(src/"BHL.csv.gz",dtype=str,keep_default_na=False)
    check(len(e)==27095 and e.source_provider.eq("nhm_adept_bhl_2026").all(),"BHL rows")
    e=e.loc[e.trait_name.eq("flower_primary_color")]
    check(len(e)==21712,"BHL colour rows")
    sp,p,coords,pn=source_data(src)
    env,complete=env_grid(src/"ECOLOGY.zip",coords)
    geo,_=load_signed(src/"GEO.zip",GEO_SHA,GEO_CSV,"output_sha256")
    check(len(geo)==18577,"Geography source")
    elev=coords[["grid_x","grid_y"]].merge(
        geo[["grid_x","grid_y","sampled_land_median_elevation_m"]],
        on=["grid_x","grid_y"],how="left",validate="one_to_one").sampled_land_median_elevation_m.to_numpy(float)
    ix=pd.MultiIndex.from_frame(coords[["grid_x","grid_y"]])
    parent_n=pn.reindex(ix,fill_value=0).to_numpy()
    check(coords.shape[0]==18577 and int(parent_n.sum())==2271852 and
          int((parent_n>0).sum())==9195 and int((parent_n>=100).sum())==5389,
          "Parent support")
    check(env.shape==(18577,7) and int(complete.sum())==12295,"Environment support")
    np.savez_compressed(out/"grid_environment.npz",grid=coords[list(GRID)].to_numpy(np.int64),
                       parent_n=parent_n,env=env,elev=elev,complete=complete)
    unique=sp.loc[~sp.species.duplicated(keep=False)].copy()
    unique["photo"]=unique.source_hue9.map(PHOTO)
    cohorts={};refs={}
    for name,fields in [("explicit_perianth",{"petal","corolla"}),
                        ("include_generic_flower",{"petal","corolla","flower"})]:
        ext,_=external_sets(e,fields)
        s=unique.merge(ext,on="species",how="inner",validate="one_to_one")
        s=s.loc[s.external_status.eq("single")&s.photo.notna()&s.key.isin(set(p.specieskey))].sort_values("key").reset_index(drop=True)
        M=membership(s,p,coords)
        cohorts[name]=record_matrix(out,name,s,M)
        for threshold in (20,50):
            ref=old["cohorts"][name]["thresholds"][str(threshold)]
            tag=f"{name}_{threshold}"
            refs[tag]={k:ref[k] for k in ("common_native_keys","common_native_incidences","eligible_parent_cells")}
            check(len(s)==ref["common_native_keys"] and M.nnz==ref["common_native_incidences"] and
                  int(((np.asarray(M.sum(axis=1)).ravel()>=threshold)&(parent_n>=100)).sum())==
                  ref["eligible_parent_cells"],"BHL cohort counts")
    s,M,n,elig,c2,pn2,support,counts=qualify(src)
    check(coords[list(GRID)].equals(c2[list(GRID)]) and pn.equals(pn2),"Shared geographic frame")
    cohorts["baseflor_north"]=record_matrix(out,"baseflor_north",s,M)
    refs["baseflor_north_20"]=dict(common_native_keys=686,common_native_incidences=141155,eligible_parent_cells=1147)
    write_kernel(out/"rainfall_kernel.py")
    source_files={x:sha(src/x) for x in ("GBIF.zip","ENV.zip","ECOLOGY.zip","GEO.zip",
                    "BHL.csv.gz","TDWG3.geojson","baseflor.xlsx","qualification.zip")}
    source_files.update({"WCVP/"+p.name:sha(p) for p in sorted((src/"WCVP").iterdir()) if p.is_file()})
    br=load(BHL)["receipt"];ar=load(BASE)["receipt"]
    for r in (br,ar):
        for x,h in r["sources"].items():check(source_files[x]==h,"Original source digest "+x)
    meta=dict(status="DERIVED_INPUTS_RECONSTRUCTED",grid_cells=len(coords),complete_environment_cells=int(complete.sum()),
              native_parent_keys=34781,native_parent_incidences=int(parent_n.sum()),
              cohorts=cohorts,refs=refs,source_sha256=source_files,
              source_code_sha256={p.name:sha(p) for p in (BHL_CODE,BASE_CODE)},
              file_sha256={p.name:sha(p) for p in sorted(out.iterdir()) if p.is_file()},
              input_schema={"grid_environment.npz":["grid(int64; x,y,zone)","parent_n","env(float64; seven columns)","elev","complete"],
                            "membership.npz":"scipy CSR cell-by-species presence; full grid and full native footprints",
                            "labels.npz":"Unicode genus, photo, external; original key order; no species names or keys",
                            "rainfall_kernel.py":"original analyze(), paired permutations, regression, omission()"},
              original_inputs_published=False)
    dump(out/"input_manifest.json",meta)
    print("MOIS_INPUT_RECONSTRUCTED",json.dumps(meta,allow_nan=False),flush=True)

def compare(actual,expected,keys,fields,exact=()):
    # Expected CSV floats loaded by round-trip parser; full precision, not
    # rounded printed values. For p/rank, require exact equality.
    d={tuple(str(r[k]) for k in keys):r for r in expected}
    check(len(d)==len(expected)==len(actual),"Comparison rows")
    seen=set();err=0.;n=0
    for r in actual:
        k=tuple(str(r[x]) for x in keys)
        check(k in d and k not in seen,"Comparison row key")
        seen.add(k);q=d[k]
        for f in fields:
            if f not in r and f not in q:continue
            v,w=r.get(f),q.get(f)
            if v is None and (w is None or (isinstance(w,float) and math.isnan(w))):continue
            check(v is not None and w is not None,"Missing value "+f)
            if f in exact:
                check(float(v)==float(w),"Exact mismatch "+f)
            e=abs(float(v)-float(w))
            check(e<=1e-10*max(1,abs(float(w))),"Numerical mismatch "+f)
            err=max(err,e);n+=1
    return dict(rows=len(actual),fields_checked=n,max_abs_error=err,exact_fields=list(exact))

def replay(inp,out):
    check(not out.exists(),"Refuse overwrite");out.mkdir(parents=True)
    meta=load(inp/"input_manifest.json")
    for f,h in meta["file_sha256"].items():check(sha(inp/f)==h,"Serialized input hash "+f)
    spec=importlib.util.spec_from_file_location("frozen_rainfall_kernel",inp/"rainfall_kernel.py")
    k=importlib.util.module_from_spec(spec);spec.loader.exec_module(k);k.self_test()
    with np.load(inp/"grid_environment.npz",allow_pickle=False) as d:
        coords=pd.DataFrame(d["grid"],columns=GRID)
        pn=d["parent_n"];env=d["env"];elev=d["elev"];complete=d["complete"]
    check(len(coords)==18577 and not coords[["grid_x","grid_y"]].duplicated().any(),"Grid replay")
    b=load(BHL);a=load(BASE);logs={x["cohort"]:x for x in b["receipt"]["cohorts"]}
    logs[a["receipt"]["meta"]["cohort"]]=a["receipt"]["meta"]
    slopes={"bhl":[],"baseflor":[]};tests={"bhl":[],"baseflor":[]}
    fits=[];om=[];ometa=[]
    for name in COHORTS:
        M=sparse.load_npz(inp/(name+"_membership.npz"))
        with np.load(inp/(name+"_labels.npz"),allow_pickle=False) as d:
            s=pd.DataFrame(d["labels"],columns=COLS)
        check(M.shape==tuple(meta["cohorts"][name]["matrix_shape"]) and M.nnz==meta["cohorts"][name]["incidences"],
              "Serialized cohort")
        tagtype="baseflor" if name=="baseflor_north" else "bhl"
        for threshold in ((20,) if tagtype=="baseflor" else (20,50)):
            tag=f"{name}_{threshold}"
            m,r,t=k.analyze(s,M,coords,pn,env,elev,complete,tag,meta["refs"][tag])
            old=logs[tag]
            for f in ("cohort","keys","incidences","original_cells","environment_cells","mobile_keys","mobile_strata","specs"):
                check(m[f]==old[f],"Metadata mismatch "+f)
            check(abs(m["rain_sd"]-old["rain_sd"])<1e-12,"Rainfall scaling mismatch")
            fits.append(m);slopes[tagtype].extend(r);tests[tagtype].extend(t)
        if tagtype=="baseflor":
            n=np.asarray(M.sum(axis=1)).ravel();elig=np.flatnonzero((n>=20)&(pn>=100))
            ometa,om=k.omission(s,M,n,elig,coords,env,elev,complete)
            check(ometa==a["receipt"]["omission"],"Omission support")
    comparison={}
    for name,old in [("bhl",b),("baseflor",a)]:
        orig=V/(name+"_slopes.csv")
        check(sha(orig)==old["receipt"]["files_sha256"]["slopes.csv"],"Original slope hash")
        expected=pd.read_csv(orig,float_precision="round_trip").to_dict("records")
        sc=compare(slopes[name],expected,SLOPE_KEYS,("beta","cluster_se","low","high"))
        tc=compare(tests[name],old["null_tests"],TEST_KEYS,
                   ("p","holm4","observed","null_expected","null_sample_mean","excess","rank","score"),
                   exact=("p","holm4","rank"))
        # Pandas serialization used by original workflow; record actual byte
        # identity separately from numerical reproducibility.
        sl=out/(name+"_slopes.csv");nt=out/(name+"_null_tests.csv")
        pd.DataFrame(slopes[name]).to_csv(sl,index=False)
        pd.DataFrame(tests[name]).to_csv(nt,index=False)
        comparison[name]={"slopes":sc,"tests":tc,
            "slopes_byte_identical":sha(sl)==old["receipt"]["files_sha256"]["slopes.csv"],
            "tests_byte_identical":sha(nt)==old["receipt"]["files_sha256"]["null_tests.csv"]}
    oc=compare(om,a["omission_white"],OM_KEYS,("beta","cluster_se","low","high"))
    pd.DataFrame(om).to_csv(out/"baseflor_omission_white.csv",index=False)
    check(len(slopes["bhl"])+len(slopes["baseflor"])==600 and len(tests["bhl"])+len(tests["baseflor"])==60 and len(om)==30,
          "Incomplete replay")
    receipt=dict(status="COMPLETE_SERIALIZED_INPUT_REAL_DATA_REPLAY",input_manifest=meta,
                 fits=fits,comparison=comparison,omission=oc,omission_support=ometa,
                 omission_byte_identical=sha(out/"baseflor_omission_white.csv")==a["receipt"]["files_sha256"]["omission_white.csv"],
                 output_sha256={p.name:sha(p) for p in sorted(out.glob("*.csv"))},
                 scope="same fixed sources and kernel; fresh real-data regression and all permutation ranks, not independent geography",
                 source_loader_used_in_replay=False,derived_inputs_uploaded=False,
                 external_deposit_created=False)
    dump(out/"receipt.json",receipt)
    print("MOIS_REAL_INPUT_REPLAY_COMPLETE",json.dumps(receipt,allow_nan=False),flush=True)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("stage",choices=["prepare","replay"])
    ap.add_argument("--source",type=Path,default=Path("source"))
    ap.add_argument("--inputs",type=Path,required=True)
    ap.add_argument("--out",type=Path)
    a=ap.parse_args()
    if a.stage=="prepare":prepare(a.source,a.inputs)
    else:
        check(a.out is not None,"Output directory required")
        replay(a.inputs,a.out)
if __name__=="__main__":main()
