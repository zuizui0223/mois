#!/usr/bin/env python3
"""Fixed paired-label local rainfall / genus composition decomposition, 2026-12-11.

This is a descriptive conditional association, not causal mediation or
unseen-species prediction. All label pairs and membership sources frozen.
"""
from __future__ import annotations
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import t
from scripts.analysis.mois_independent_bhl_matched_turnover_20261206 import (
    BHL_SHA, PALETTE, PHOTO, source_data, external_sets, digest, assert_ok,
)
from scripts.analysis.mois_bhl_accepted_identity_guard_20261208 import OLD, RECEIPT_SHA
from scripts.analysis.mois_bhl_environment_transfer_20261208 import env_grid
from scripts.analysis.mois_native_intro_hue9_highland_environment_FE_20261118 import (
    load_signed, GEO_SHA, GEO_CSV,
)

SEED=20261211
DRAWS=999
SOURCES=("photo","external")
COMPONENTS=("total","genus_mass","within_genus","range_affinity_within_genus","strict_residual")
SPECS=("within500","within1000","pooled")
PREDICTORS=("log_rain","temperature","elevation","log_richness")

def groups_matrix(c):
    c=np.asarray(c,int)
    return sparse.csr_matrix((np.ones(len(c)),(np.arange(len(c)),c)),
                             shape=(len(c),int(c.max())+1))

def group_means(Y,c):
    G=groups_matrix(c)
    n=np.asarray(G.sum(axis=0)).ravel()
    assert_ok((n>0).all(),"Empty group")
    return np.asarray(G @ ((G.T @ Y)/n[:,None]))

def block_codes(coords, size):
    return pd.factorize(pd.MultiIndex.from_arrays(
        [coords.zone,coords.grid_x//size,coords.grid_y//size]),sort=True)[0]

def demean(x,c):
    c=np.asarray(c)
    n=np.bincount(c)
    sm=np.zeros((len(n),x.shape[1]))
    np.add.at(sm,c,x)
    return x-sm[c]/n[c,None]

def design(coords,X,spec):
    if spec=="pooled":
        keep=np.arange(len(coords)); Z=np.column_stack([X,np.ones(len(X))])
        fe=None
    else:
        k=5 if spec=="within500" else 10
        g=block_codes(coords,k); keep=np.flatnonzero(np.bincount(g)[g]>=2)
        fe=block_codes(coords.iloc[keep],k)
        Z=demean(X[keep],fe)
    cluster=block_codes(coords.iloc[keep],10)
    ng=int(cluster.max())+1
    df=len(keep)-Z.shape[1]-(int(fe.max())+1 if fe is not None else 0)
    assert_ok(len(keep)>100 and ng>=20 and df>0 and
              np.linalg.matrix_rank(Z)==Z.shape[1],"Insufficient or singular design")
    P=np.linalg.pinv(Z)
    assert_ok(np.max(abs(P@Z-np.eye(Z.shape[1])))<1e-8,"Regression operator invalid")
    return keep, Z, P, fe, cluster, ng, df

def regression(Y,Z,P,fe,cluster,ng,df):
    Q=demean(Y,fe) if fe is not None else Y
    beta=P@Q
    e=Q-Z@beta
    score=np.zeros((ng,Y.shape[1]))
    np.add.at(score,cluster,P[0,:,None]*e)
    se=np.sqrt((score**2).sum(axis=0)*ng/(ng-1)*(len(Y)-1)/df)
    critical=t.ppf(.975,ng-1)
    return beta[0],se,beta[0]-critical*se,beta[0]+critical*se

def holm(p):
    p=np.asarray(p,float)
    i=np.argsort(p,kind="stable")
    out=np.empty_like(p)
    out[i]=np.minimum(1,np.maximum.accumulate(p[i]*(len(p)-np.arange(len(p)))))
    return out

def ranks(obs,draw,mu):
    # Conditional expectation is analytical, fixed by label counts.
    # Use the same centered statistic for observed and simulated mappings.
    r=np.vstack([obs,draw])-mu[None,:]
    white=np.abs(r[:,0])
    pwhite=float(np.mean(white>=white[0]-1e-12))
    cov=np.cov(r,rowvar=False)
    inv=np.linalg.pinv(cov,hermitian=True,rcond=1e-10)
    q=np.einsum("ij,jk,ik->i",r,inv,r)
    pjoint=float(np.mean(q>=q[0]-1e-12))
    return pwhite,pjoint,int(np.linalg.matrix_rank(cov,tol=np.max(np.abs(cov))*1e-10)),float(q[0])

def paired_maps(sc,mobile,draws,seed):
    n=len(sc)
    rng=np.random.default_rng(seed)
    identity=np.arange(n,dtype=np.int32)
    # np.tile repeats the vector along columns; the second repeat must be 1.
    maps=np.tile(identity,(draws,1))
    assert_ok(maps.shape==(draws,n),"Permutation shape")
    for i in range(draws):
        for ix in mobile:
            maps[i,ix]=rng.permutation(ix)
        assert_ok(np.array_equal(sc[maps[i]],sc) and
                  np.array_equal(np.sort(maps[i]),identity),"Invalid permutation")
    return maps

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
    rows=[];tests=[];meta=[];closure=0.
    for spec in SPECS:
        keep,Z,P,fe,cl,ng,df=design(c,X,spec)
        K=A[keep]
        w=P[0].copy()
        # Centering operator also applied to the linear contrast weights.
        if fe is not None:w=demean(w[:,None],fe).ravel()
        v=np.asarray(K.T @ w).ravel()*100
        meta.append(dict(spec=spec,cells=len(keep),clusters1000=ng,FE_groups=0 if fe is None else int(fe.max())+1))
        spec_tests=[]
        for source in SOURCES:
            y=Y[source]
            gm=group_means(y,gc); sm=group_means(y,sc)
            obs=100*(K@y); B=100*(K@gm); S=100*(K@sm)
            outcomes=(obs,B,obs-B,S-B,obs-S)
            vals=[]
            for name,o in zip(COMPONENTS,outcomes):
                b,se,lo,hi=regression(o,Z,P,fe,cl,ng,df)
                vals.append(b)
                for h in range(4):
                    rows.append(dict(cohort=tag,spec=spec,source=source,component=name,
                                     hue=PALETTE[h],beta=float(b[h]),cluster_se=float(se[h]),
                                     low=float(lo[h]),high=float(hi[h])))
            closure=max(closure,float(np.max(abs(vals[0]-vals[1]-vals[2]))),
                        float(np.max(abs(vals[2]-vals[3]-vals[4]))),
                        float(np.max(abs(v@y-vals[0]))),float(np.max(abs(v@sm-(vals[1]+vals[3])))))
            draw=np.empty((DRAWS,4))
            for i in range(DRAWS):draw[i]=v@y[maps[i]]
            mu=v@sm
            pw,pj,rank,score=ranks(v@y,draw,mu)
            spec_tests.extend([dict(cohort=tag,spec=spec,source=source,test="white",
                                    p=pw,observed=float((v@y)[0]),null_expected=float(mu[0]),
                                    null_sample_mean=float(draw[:,0].mean()),excess=float((v@y-mu)[0])),
                               dict(cohort=tag,spec=spec,source=source,test="joint_four",
                                    p=pj,rank=rank,score=score)])
        for x,padj in zip(spec_tests,holm([x["p"] for x in spec_tests])):
            x["holm4"]=float(padj)
        tests.extend(spec_tests)
    assert_ok(closure<1e-8,"Component slope identity failed")
    return dict(cohort=tag,keys=len(s),incidences=int(M.nnz),original_cells=int(eligible.sum()),
                environment_cells=len(valid),rain_sd=float(sd[0]),mobile_keys=int(sum(len(x) for x in mobile)),
                mobile_strata=len(mobile),closure=closure,specs=meta),rows,tests

def self_test():
    c=np.array([0,0,1,1,2]);y=np.eye(4)[[0,1,2,3,1]]
    mu=group_means(y,c)
    assert np.allclose(mu[0],[.5,.5,0,0]) and np.array_equal(mu[4],y[4])
    assert np.allclose(demean(y,c),y-mu)
    assert np.allclose(holm([.01,.03,.2,.9]),[.04,.09,.4,.9])
    obs=np.array([1.,-1,0,0]);d=np.array([obs,-obs])
    assert ranks(obs,d,np.zeros(4))[0]==1
    mp=paired_maps(c,[np.array([0,1]),np.array([2,3])],31,SEED)
    assert mp.shape==(31,5) and np.all(mp[:,4]==4)
    assert np.array_equal(mp,paired_maps(c,[np.array([0,1]),np.array([2,3])],31,SEED))
    assert len(np.unique(mp,axis=0))>1
    print("LOCAL_MOISTURE_SELF_TEST_PASS",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--source",type=Path);ap.add_argument("--out",type=Path)
    ap.add_argument("--self-test",action="store_true");a=ap.parse_args();self_test()
    if a.self_test:return
    assert_ok(digest(OLD/"receipt.json")==RECEIPT_SHA,"Prior receipt drift")
    old=json.loads((OLD/"receipt.json").read_text())
    for fn,h in old["output_sha256"].items():assert_ok(digest(OLD/fn)==h,"Prior member drift")
    assert_ok(digest(a.source/"BHL.csv.gz")==BHL_SHA,"BHL source changed")
    e=pd.read_csv(a.source/"BHL.csv.gz",dtype=str,keep_default_na=False)
    assert_ok(len(e)==27095 and e.source_provider.eq("nhm_adept_bhl_2026").all(),"BHL rows changed")
    e=e.loc[e.trait_name.eq("flower_primary_color")]
    assert_ok(len(e)==21712,"BHL colour source changed")
    sp,p,coords,pn=source_data(a.source)
    env,complete=env_grid(a.source/"ECOLOGY.zip",coords)
    geo,_=load_signed(a.source/"GEO.zip",GEO_SHA,GEO_CSV,"output_sha256")
    assert_ok(len(geo)==18577,"Geography frame drift")
    elev=coords[["grid_x","grid_y"]].merge(geo[["grid_x","grid_y","sampled_land_median_elevation_m"]],
              on=["grid_x","grid_y"],how="left",validate="one_to_one").sampled_land_median_elevation_m.to_numpy(float)
    ix=pd.MultiIndex.from_frame(coords[["grid_x","grid_y"]]); parent_n=pn.reindex(ix,fill_value=0).to_numpy()
    unique=sp.loc[~sp.species.duplicated(keep=False)].copy();unique["photo"]=unique.source_hue9.map(PHOTO)
    metas=[];rows=[];tests=[]
    for cohort,fields in [("explicit_perianth",{"petal","corolla"}),("include_generic_flower",{"petal","corolla","flower"})]:
        ext,_=external_sets(e,fields)
        s=unique.merge(ext,on="species",how="inner",validate="one_to_one")
        s=s.loc[s.external_status.eq("single")&s.photo.notna()&s.key.isin(set(p.specieskey))].sort_values("key").reset_index(drop=True)
        q=p.loc[p.specieskey.isin(s.key)]
        ii=ix.get_indexer(pd.MultiIndex.from_frame(q[["grid_x","grid_y"]]))
        jj=pd.Index(s.key).get_indexer(q.specieskey)
        assert_ok((ii>=0).all() and (jj>=0).all(),"Membership key drift")
        M=sparse.csr_matrix((np.ones(len(q)),(ii,jj)),shape=(len(coords),len(s)))
        assert_ok(M.nnz==len(q),"Duplicate incidence")
        for threshold in (20,50):
            tag=f"{cohort}_{threshold}"
            m,rr,tt=analyze(s,M,coords,parent_n,env,elev,complete,tag,old["cohorts"][cohort]["thresholds"][str(threshold)])
            metas.append(m);rows.extend(rr);tests.extend(tt)
            print("MOIS_LOCAL_MOISTURE_COHORT",json.dumps(m,allow_nan=False),flush=True)
            print("MOIS_LOCAL_MOISTURE_WHITE",json.dumps([x for x in rr if x["hue"]=="white"],allow_nan=False),flush=True)
            print("MOIS_LOCAL_MOISTURE_TESTS",json.dumps(tt,allow_nan=False),flush=True)
    assert_ok(len(rows)==480 and len(tests)==48,"Incomplete result family")
    a.out.mkdir(parents=True,exist_ok=False)
    pd.DataFrame(rows).to_csv(a.out/"slopes.csv",index=False)
    pd.DataFrame(tests).to_csv(a.out/"null_tests.csv",index=False)
    receipt=dict(status="COMPLETE_MATCHED_LOCAL_MOISTURE",cohorts=metas,
                 primary="explicit_perianth_20 / within500 / paired strict null / Holm4",
                 predictors=PREDICTORS,draws=DRAWS,seed=SEED,paired_label_permutation=True,
                 sources={x:digest(a.source/x) for x in ("GBIF.zip","ENV.zip","ECOLOGY.zip","GEO.zip","BHL.csv.gz","TDWG3.geojson")},
                 files_sha256={f.name:digest(f) for f in sorted(a.out.glob("*.csv"))})
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print("MOIS_LOCAL_MOISTURE_COMPLETE",json.dumps(receipt,allow_nan=False),flush=True)

if __name__=="__main__":main()
