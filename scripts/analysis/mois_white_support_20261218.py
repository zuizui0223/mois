"""Photographic white support sensitivity in white rainfall slopes, fixed membership."""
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
    photo=s.photo.eq("white").to_numpy()
    text=s.external.eq("white").to_numpy()
    both=photo & text
    multi=s.hue_status.isin(["sampled_multicolour","multicolour_candidate"]).to_numpy()
    w=s.observed_mean_white.to_numpy(float)
    assert np.isfinite(w).all() and s.hue_status.nunique()<=4
    assert set(s.hue_status)<=set(["sampled_multicolour","multicolour_candidate","provisional_single","sampling_consensus_single"])
    cols={"photo":photo,"external":text}
    for tag,mask in [("both",both),("photo",photo)]:
        cols[tag]=mask
        cols[tag+"_multiple"]=mask&multi
        cols[tag+"_lower"]=mask&~multi&(w<.8)
        for cut in (60,70,80,90):
            cols[tag+"_single"+str(cut)]=mask&~multi&(w>=cut/100)
        cols[tag+"_single"]=mask&~multi
        cols[tag+"_without_two"]=mask&~s.genus.isin(["Stachys","Collinsia"]).to_numpy()
    if name!="baseflor_north":
        literal=s.species.map(lambda sp: terms[sp]=={"white"}).to_numpy()
        assert (literal<=text).all()
        cols["literal"]=literal
        cols["qualified"]=text&~literal
        cols["literal_both"]=literal&photo
        cols["literal_strict"]=literal&photo&~multi&(w>=.8)
    if "external_set" in s:
        cols["text_multi_white"]=s.external_set.fillna("").str.split("|",regex=False).map(lambda x: "white" in x and len(x)>1).to_numpy()
    labels=np.column_stack(list(cols.values())).astype(float)
    print("SUMMARY",name,len(s),dict(zip(cols,labels.sum(0).astype(int).tolist())))
    np.savez_compressed(name+".npz",grid=coords.iloc[valid][list(GRID)].to_numpy(int),n=n[valid],
        colnames=np.array(list(cols)),totals=labels.sum(0),size=len(s),outcomes=100*(M[valid]@labels)/n[valid,None])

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
    cohorts={};refs={}
    for name,fields in [("explicit_perianth",{"petal","corolla"}),
                        ("include_generic_flower",{"petal","corolla","flower"})]:
        terms=defaultdict(set)
        for rec in e.itertuples(index=False):
            for organ,val in FIELD.findall(rec.source_excerpt):
                if organ.lower() in fields:
                    terms[rec.accepted_species].update(t.strip().lower() for t in val.split(","))
        ext,_=external_sets(e,fields)
        s=unique.merge(ext,on="species",how="inner",validate="one_to_one")
        s=s.loc[s.external_status.eq("single")&s.photo.notna()&s.key.isin(set(p.specieskey))].sort_values("key").reset_index(drop=True)
        M=membership(s,p,coords)

        export(s,M,coords,parent_n,name)
        if name=="explicit_perianth":
            full=unique.merge(ext,on="species",how="inner",validate="one_to_one")
            full=full[full.external_status.isin(["single","multiple"]) & full.photo.notna() & full.key.isin(p.specieskey)].sort_values("key").reset_index(drop=True)
            assert len(full)>len(s) and set(s.key)<=set(full.key)
            export(full,membership(full,p,coords),coords,parent_n,"expanded_perianth")
    s,M,n,elig,c2,pn2,support,counts=qualify(src)
    check(coords[list(GRID)].equals(c2[list(GRID)]) and pn.equals(pn2),"Shared grid")
    export(s,M,coords,parent_n,"baseflor_north")

if __name__=="__main__":
    main(Path("source"))
