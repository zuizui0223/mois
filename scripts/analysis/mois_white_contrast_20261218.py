"""Paired source contrast in white rainfall slopes, fixed membership."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import t
from scripts.analysis.mois_bhl_local_moisture_partition_20261211 import (
    SPECS, SOURCES, PALETTE, assert_ok, design, regression, paired_maps,
    group_means, demean, holm, SEED, DRAWS)
from scripts.analysis.mois_real_input_replay_20261213 import (
    COHORTS, GRID, COLS, V, load, sha, BHL, BASE)

def analyze(s,M,coords,parent_n,env,elev,complete,tag,ref):
    n=np.asarray(M.sum(axis=1)).ravel()
    f=np.asarray(M.sum(axis=0)).ravel()
    assert_ok(len(s)==ref["common_native_keys"] and M.nnz==ref["common_native_incidences"] and (f>0).all(),"Cohort changed")
    threshold=int(tag.rsplit("_",1)[1])
    eligible=(n>=threshold)&(parent_n>=100)
    assert_ok(eligible.sum()==ref["eligible_parent_cells"],"Eligible support changed")
    valid=np.flatnonzero(eligible & complete & np.isfinite(elev))
    c=coords.iloc[valid].reset_index(drop=True)
    X=np.column_stack([env[valid,1],env[valid,0],elev[valid],np.log1p(n[valid])])
    sd=X.std(axis=0,ddof=0)
    assert_ok(len(valid)>100 and (sd>0).all(),"Insufficient environment support")
    X=(X-X.mean(axis=0))/sd
    A=(sparse.diags(1/n[valid])@M[valid]).tocsr()
    assert_ok(np.allclose(A.sum(axis=1),1),"Membership weights do not close")
    genus=s.genus.to_numpy(str)
    gc=pd.factorize(genus,sort=True)[0]
    zcount=np.column_stack([np.asarray(M[coords.zone.to_numpy()==z].sum(axis=0)).ravel() for z in range(6)])
    aff=np.where(zcount.max(axis=1)/f>=.65,zcount.argmax(axis=1),6)
    fc=np.digitize(f,[2,6,21,101])
    sc=pd.factorize(pd.MultiIndex.from_arrays([genus,fc,aff]),sort=True)[0]
    Y={name:np.eye(4)[[PALETTE.index(v) for v in s[name]]] for name in SOURCES}
    paired=np.column_stack([Y[nm].argmax(axis=1) for nm in SOURCES])
    idxs=[np.flatnonzero(sc==k) for k in range(int(sc.max())+1)]
    mobile=[ix for ix in idxs if len(ix)>1 and len(np.unique(paired[ix],axis=0))>1]
    # Synchronous mappings of paired labels preserve both margins and agreement.
    maps=paired_maps(sc,mobile,DRAWS,SEED)

    x=Y["photo"][:,0]
    y=Y["external"][:,0]
    delta=x-y
    gm=group_means(delta[:,None],gc).ravel()
    sm=group_means(delta[:,None],sc).ravel()
    labels=np.column_stack([x,y,delta,x*(1-y),y*(1-x),x*y,gm,sm-gm,delta-sm])
    for spec in SPECS:
        keep,Z,P,fe,cl,ng,df=design(c,X,spec)
        K=A[keep]
        beta,se,lo,hi=regression(100*(K@labels),Z,P,fe,cl,ng,df)
        w=P[0] if fe is None else demean(P[0,:,None],fe).ravel()
        v=np.asarray(K.T@w).ravel()*100
        assert_ok(np.allclose(v@labels,beta,atol=1e-9,rtol=0),"coefficient closure")
        assert_ok(np.max(np.abs([beta[0]-beta[1]-beta[2],beta[3]-beta[4]-beta[2],
                  beta[5]+beta[3]-beta[0],beta[6:9].sum()-beta[2]]))<1e-9,"paired closure")
        orig=old[(old.cohort==tag)&(old.spec==spec)&(old.component=="total")&(old.hue=="white")]
        assert_ok(len(orig)==2 and np.allclose(orig.set_index("source").loc[list(SOURCES),"beta"],
                  beta[:2],atol=1e-9,rtol=0),"frozen slopes")
        null=delta[maps]@v-v@sm
        pperm=(1+np.sum(abs(null)>=abs(beta[8])-1e-12))/(DRAWS+1)
        p=2*t.sf(abs(beta[2])/se[2],ng-1)
        yield dict(cohort=tag,spec=spec,cells=len(keep),clusters=ng,
                   photo=beta[0],external=beta[1],difference=beta[2],low=lo[2],high=hi[2],
                   photo_only=beta[3],external_only=beta[4],both=beta[5],
                   genus=beta[6],range_region=beta[7],residual=beta[8],
                   p=p,perm=pperm,rain_sd=sd[0])

inp=Path("local_derived_inputs")
meta=load(inp/"input_manifest.json")
for f,h in meta["file_sha256"].items():
    assert_ok(sha(inp/f)==h,"derived hash")
d=np.load(inp/"grid_environment.npz",allow_pickle=False)
coords=pd.DataFrame(d["grid"],columns=GRID)
rows=[]
for name in COHORTS:
    base=name=="baseflor_north"
    file=V/("baseflor_slopes.csv" if base else "bhl_slopes.csv")
    assert_ok(sha(file)==load(BASE if base else BHL)["receipt"]["files_sha256"]["slopes.csv"],"archive")
    old=pd.read_csv(file)
    M=sparse.load_npz(inp/(name+"_membership.npz"))
    s=pd.DataFrame(np.load(inp/(name+"_labels.npz"),allow_pickle=False)["labels"],columns=COLS)
    for threshold in ((20,) if base else (20,50)):
        tag=f"{name}_{threshold}"
        rows.extend(analyze(s,M,coords,d["parent_n"],d["env"],d["elev"],d["complete"],tag,meta["refs"][tag]))
out=pd.DataFrame(rows)
assert_ok(len(out)==15 and not out.isna().any().any(),"complete rows")
for key in ["p","perm"]:
    out[key+"_holm"]=holm(out[key])
out.to_csv("white_contrast.csv",index=False)
for line in Path("white_contrast.csv").read_text().splitlines():
    print("WHITECSV",line)
