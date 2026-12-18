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


from scripts.analysis.mois_real_input_replay_20261213 import membership, check

def export(s,M,coords,parent_n,name):
    n=np.asarray(M.sum(axis=1)).ravel()
    f=np.asarray(M.sum(axis=0)).ravel()
    valid=np.flatnonzero((n>=20)&(parent_n>=100))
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

    # Whole-cell aggregates only. No taxa, species-level labels or membership matrices.
    counts=M[valid]@delta[maps].T
    assert np.max(abs(counts))<32767
    np.savez_compressed(name+".npz",grid=coords.iloc[valid][list(GRID)].to_numpy(int),
        n=n[valid],outcomes=100*(A@labels),null_counts=counts.astype(np.int16))
    print(name,len(s),len(valid),M.nnz)

def main(src):
    from scripts.analysis.mois_bhl_local_moisture_partition_20261211 import (
        OLD,RECEIPT_SHA,BHL_SHA,PHOTO,source_data,external_sets,env_grid,
        load_signed,GEO_SHA,GEO_CSV,
    )
    from scripts.analysis.mois_baseflor_local_moisture_partition_20261211 import qualify
    check(sha(OLD/"receipt.json")==RECEIPT_SHA,"Prior BHL receipt")
    old=load(OLD/"receipt.json")
    for fn,h in old["output_sha256"].items():check(sha(OLD/fn)==h,"Prior member drift")
    check(sha(src/"BHL.csv.gz")==BHL_SHA,"BHL digest")
    e=pd.read_csv(src/"BHL.csv.gz",dtype=str,keep_default_na=False)
    check(len(e)==27095 and e.source_provider.eq("nhm_adept_bhl_2026").all(),"BHL rows")
    e=e.loc[e.trait_name.eq("flower_primary_color")]
    check(len(e)==21712,"BHL colour rows")
    sp,p,coords,pn=source_data(src)

    ix=pd.MultiIndex.from_frame(coords[["grid_x","grid_y"]])
    parent_n=pn.reindex(ix,fill_value=0).to_numpy()
    unique=sp.loc[~sp.species.duplicated(keep=False)].copy()
    unique["photo"]=unique.source_hue9.map(PHOTO)
    cohorts={};refs={}
    for name,fields in [("explicit_perianth",{"petal","corolla"}),
                        ("include_generic_flower",{"petal","corolla","flower"})]:
        ext,_=external_sets(e,fields)
        s=unique.merge(ext,on="species",how="inner",validate="one_to_one")
        s=s.loc[s.external_status.eq("single")&s.photo.notna()&s.key.isin(set(p.specieskey))].sort_values("key").reset_index(drop=True)
        M=membership(s,p,coords)

        export(s,M,coords,parent_n,name)
    s,M,n,elig,c2,pn2,support,counts=qualify(src)
    check(coords[list(GRID)].equals(c2[list(GRID)]) and pn.equals(pn2),"Shared grid")
    export(s,M,coords,parent_n,"baseflor_north")

if __name__=="__main__":
    main(Path("source"))
