"""Aggregate botanical colour sets by cell for paired comparisons."""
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
    valid=np.flatnonzero((n>=20)&(parent_n>=100))
    hues=["white","yellow_orange","red_pink","blue_purple"]
    y=np.array([[h in v.split("|") for h in hues] for v in s.external_set],int)
    m=y.sum(1)>1
    assert (y.sum(1)>=1).all() and np.array_equal(m,s.external_status.eq("multiple"))
    if name=="explicit_perianth":
        assert (len(s),m.sum(),y[:,0].sum(),m@y[:,0])==(1974,845,985,602)
    if name!="explicit_perianth":return
    take=y[:,1].astype(bool)
    a=s[take].reset_index(drop=True)
    K=M[valid][:,take].tocsr()
    z=y[take]@np.array([1,0,2,4])
    multi=(z>0).astype(float)
    cols={"code"+str(i):(z==i).astype(float) for i in range(8)}
    tips=pd.read_csv("source/tips.csv")
    tips["binomial"]=tips.species.str.replace("_"," ",regex=False)
    edge=pd.read_csv("source/edges.csv")
    parent=dict(zip(edge.child,edge.parent))
    lens=dict(zip(edge.child,edge.length))
    from functools import lru_cache
    @lru_cache(None)
    def depth(i):
        return depth(parent[i])+lens[i] if i in parent else 0.
    t=a.species.map(tips.set_index("binomial").tip)
    match=t.notna().values
    ids=t[match].astype(int).values
    heights=np.array([depth(i) for i in ids])
    print("TREE",len(ids),heights.min(),heights.max())
    def cut(i,target):
        while i in parent and depth(parent[i])>=target:i=parent[i]
        return i
    cols["tip"]=match.astype(float)
    cols["tip_multi"]=match*multi
    rng=np.random.default_rng(20261218)
    extra={}
    def partition(label,mask,groups,perm=False):
        g=pd.factorize(groups,sort=True)[0]
        v=multi[mask]
        expect=group_means(v[:,None],g).ravel()
        cols[label]=np.zeros(len(a))
        cols[label][mask]=expect
        mobile=[np.where(g==i)[0] for i in np.unique(g) if 0<expect[g==i][0]<1]
        print("BLOCK",label,len(g),len(set(g)),sum(map(len,mobile)))
        if perm:
            sim=np.tile(v,(999,1))
            for ix in mobile:
                sim[:,ix]=v[ix][np.argsort(rng.random((999,len(ix))),axis=1)]
            extra[label+"_null"]=(K[:,mask]@sim.T).astype(np.int16)
    partition("genus",np.ones(len(a),bool),a.genus,True)
    partition("tip_genus",match,a.genus[match],True)
    partition("tip_family",match,tips.set_index("tip").loc[ids,"family"].fillna("unknown"))
    for pct in (50,80,95):
        groups=np.array([cut(i,np.median(heights)*pct/100) for i in ids])
        partition("tip_cut"+str(pct),match,groups,pct==80)
    np.savez_compressed("yellow.npz",grid=coords.iloc[valid][list(GRID)].to_numpy(int),
        n=n[valid],counts=M[valid]@y,values=K@np.column_stack(list(cols.values())),
        names=np.array(list(cols)),totals=np.column_stack(list(cols.values())).sum(0),**extra)

def main(src):
    global terms
    from collections import defaultdict
    from scripts.analysis.mois_independent_bhl_matched_turnover_20261206 import FIELD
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
    from scripts.analysis.mois_independent_flora_support_20261209 import resolve,baseflor_value
    q=pd.read_excel(src/"baseflor.xlsx",sheet_name="baseflor",dtype=str).fillna("")
    q=q[q.rang_taxinomique.eq("esp")&q.couleur_fleur.ne("")]
    for name,fields in [("explicit_perianth",{"petal","corolla"}),
                        ("generic",{"petal","corolla","flower"}),("baseflor",None)]:
        ext=external_sets(e,fields)[0] if fields else resolve(list(zip(q.nomH,q.couleur_fleur)),baseflor_value)
        full=unique.merge(ext,on="species",how="inner",validate="one_to_one")
        full=full[full.external_status.isin(["single","multiple"]) & full.photo.notna() & full.key.isin(p.specieskey)].sort_values("key").reset_index(drop=True)
        export(full,membership(full,p,coords),coords,parent_n,name)

if __name__=="__main__":
    main(Path("source"))
