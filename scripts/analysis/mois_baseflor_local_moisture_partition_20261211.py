#!/usr/bin/env python3
"""Baseflor replication of the frozen BHL local-rainfall genus partition.

No tree estimation or prediction refit. Replay the previously qualified exact
686-key cohort from the signed identity archive and original workbook. Shared
GBIF memberships, photo catalogue and climatic frame; independent label source.
"""
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scripts.analysis.mois_baseflor_northern_replication_20261209 import (
    QUAL, archived_identities, BASEFLOR_SHA, BHL_SHA, PALETTE, PHOTO,
    source_data, digest, assert_ok, get_wcvp_source, match_gbif_to_wcvp,
    resolve, baseflor_value, memberships, QUAL_ZIP_SHA,
)
from scripts.analysis.mois_independent_flora_support_20261209 import self_test as flora_test
from scripts.analysis.mois_bhl_local_moisture_partition_20261211 import (
    analyze, self_test as partition_test, env_grid, load_signed, GEO_SHA, GEO_CSV,
    group_means, design, regression, SOURCES, COMPONENTS, PREDICTORS,
    DRAWS, SEED,
)

QUAL_BLOB="cfd7812f068f75d1d3e87a6a6f5c7e95725e4c55"
TAG="baseflor_north_20"
ZONES=(0,2,4)

def qualify(src):
    b=QUAL.read_bytes()
    assert_ok(hashlib.sha1(b"blob "+str(len(b)).encode()+b"\x00"+b).hexdigest()==QUAL_BLOB,
              "Qualification receipt Git blob drift")
    qual=json.loads(b)
    assert_ok(qual["status"]=="COMPLETE_SOURCE_QUALIFICATION" and not qual["prediction_outcomes_opened"],
              "Qualification receipt status")
    frozen=archived_identities(src/"qualification.zip",qual)
    assert_ok(len(frozen)==686 and frozen.key.is_unique and frozen.wcvp_id.is_unique,
              "Frozen identity support")
    assert_ok(digest(src/"baseflor.xlsx")==BASEFLOR_SHA and digest(src/"BHL.csv.gz")==BHL_SHA,
              "Colour source drift")
    old=pd.read_csv(src/"BHL.csv.gz",dtype=str,keep_default_na=False)
    assert_ok(len(old)==27095 and old.source_provider.eq("nhm_adept_bhl_2026").all(),"BHL rows")
    prior_names=set(old.loc[old.trait_name.eq("flower_primary_color"),"accepted_species"])
    sp,p,coords,pn=source_data(src)
    nm,_,_=get_wcvp_source(src/"WCVP")
    ids=match_gbif_to_wcvp(sp,nm).set_index("key").wcvp_accepted_plant_name_id
    nm=nm.loc[nm.wcvp_match_state.eq("unique_exact_name_to_accepted_id")&
              nm.wcvp_accepted_plant_name_id.ne(""),
              ["source_species_exact_binomial","wcvp_accepted_plant_name_id"]].drop_duplicates()
    n=nm.groupby("source_species_exact_binomial").wcvp_accepted_plant_name_id.nunique()
    nm=nm.loc[nm.source_species_exact_binomial.isin(n.index[n.eq(1)])]
    prior_ids=set(nm.loc[nm.source_species_exact_binomial.isin(prior_names),"wcvp_accepted_plant_name_id"])
    assert_ok(len(prior_names)==7966 and len(prior_ids)==5453,"BHL exclusion reference drift")
    raw=pd.read_excel(src/"baseflor.xlsx",sheet_name="baseflor",dtype=str).fillna("")
    q=raw.loc[raw.rang_taxinomique.eq("esp")&raw.couleur_fleur.ne("")]
    assert_ok(len(q)==5287 and q.nomH.nunique()>=4189,"Workbook source rows")
    x=resolve(list(zip(q.nomH,q.couleur_fleur)),baseflor_value)
    assert_ok(len(x)==4189 and int(x.external_status.eq("single").sum())==3138,"Workbook parsing drift")
    uniq=sp.loc[~sp.species.duplicated(keep=False)].copy()
    uniq["photo"]=uniq.source_hue9.map(PHOTO)
    uniq["accepted_id"]=uniq.key.map(ids)
    m=uniq.merge(x,on="species",how="inner",validate="one_to_one")
    common=m.loc[m.external_status.eq("single")&m.photo.notna()&m.key.isin(set(p.specieskey))].copy()
    assert_ok(len(common)==1511 and common.accepted_id.notna().all(),"Native common frame")
    q=common.loc[~common.species.isin(prior_names)&~common.accepted_id.isin(prior_ids)&
                 ~common.accepted_id.duplicated(keep=False)].copy()
    assert_ok(len(q)==923,"BHL-disjoint native keys")
    s=q.loc[q.key.astype(str).isin(frozen.key)].sort_values("key").reset_index(drop=True)
    assert_ok(len(s)==686 and s.accepted_id.is_unique and not s.species.isin(prior_names).any()
              and not s.accepted_id.isin(prior_ids).any(),"Frozen BHL-disjoint key subset")
    actual=pd.DataFrame({"key":s.key.astype(str),"species":s.species,
                         "wcvp_id":s.accepted_id.astype(str),"genus":s.genus})
    actual=actual.sort_values("key").reset_index(drop=True).astype(str)
    assert_ok(actual.equals(frozen[actual.columns].sort_values("key").reset_index(drop=True).astype(str)),
              "Frozen qualified identity replay")
    # Family and TPL-tip membership were established by the prior qualification.
    # No new tree data needed for a genus-composition association.
    support=next(x for x in qual["support"] if x["frame"]=="full_exact_workbook")
    M,n,elig,A=memberships(s,p,coords,pn)
    assert_ok(len(s)==support["exact_tree_keys"]==686 and
              M.nnz==support["native_incidences"]==141155 and
              len(elig)==support["eligible_cells"]==1147,"Frozen native membership support")
    folds=[x for x in qual["folds"] if x["frame"]=="full_exact_workbook"]
    counts={str(z):int((coords.zone.to_numpy()[elig]==z).sum()) for z in range(6)}
    assert_ok(counts=={str(x["zone"]):x["eligible_cells"] for x in folds}==
              {"0":60,"1":0,"2":732,"3":0,"4":355,"5":0},"Frozen geographic support")
    actual_classes={name:{k:int(s[name].eq(k).sum()) for k in PALETTE} for name in SOURCES}
    assert_ok(actual_classes==support["class_counts"],"Paired colour margin drift")
    return s,M,n,elig,coords,pn,support,counts

def omission(s,M,n,elig,coords,env,elev,complete):
    # Common SD and full-catalogue genus/strict expectations are fixed across
    # omissions. No target/label retraining and no additional null tests.
    valid=elig[complete[elig]&np.isfinite(elev[elig])]
    c=coords.iloc[valid].reset_index(drop=True)
    X=np.column_stack([env[valid,1],env[valid,0],elev[valid],np.log1p(n[valid])])
    sd=X.std(axis=0,ddof=0)
    X=(X-X.mean(axis=0))/sd
    A=(sparse.diags(1/n[valid])@M[valid]).tocsr()
    f=np.asarray(M.sum(axis=0)).ravel()
    g=s.genus.to_numpy(str)
    gc=pd.factorize(g,sort=True)[0]
    zcount=np.column_stack([np.asarray(M[coords.zone.to_numpy()==z].sum(axis=0)).ravel() for z in range(6)])
    aff=np.where(zcount.max(axis=1)/f>=.65,zcount.argmax(axis=1),6)
    sc=pd.factorize(pd.MultiIndex.from_arrays([g,np.digitize(f,[2,6,21,101]),aff]),sort=True)[0]
    yy={name:np.eye(4)[[PALETTE.index(v) for v in s[name]]] for name in SOURCES}
    targets={}
    for name,y in yy.items():
        O=100*(A@y); G=100*(A@group_means(y,gc)); S=100*(A@group_means(y,sc))
        targets[name]=(O,G,O-G,S-G,O-S)
    meta=[]; rows=[]
    for z in ZONES:
        ii=np.flatnonzero(c.zone.to_numpy()!=z)
        try:
            keep,Z,P,fe,cl,ng,df=design(c.iloc[ii].reset_index(drop=True),X[ii],"within500")
        except ValueError as e:
            # Structural covariate/support gate only; no outcomes were fitted.
            meta.append(dict(omitted_zone=z,status="HOLD_DESIGN",reason=str(e),available_cells=len(ii)))
            continue
        meta.append(dict(omitted_zone=z,status="COMPLETE",available_cells=len(ii),
                         fit_cells=len(keep),FE_groups=int(fe.max())+1,clusters1000=ng))
        for name in SOURCES:
            out=[]
            for component,o in zip(COMPONENTS,targets[name]):
                b,se,lo,hi=regression(o[ii[keep]],Z,P,fe,cl,ng,df)
                out.append(b)
                rows.append(dict(omitted_zone=z,source=name,component=component,
                                 hue="white",beta=float(b[0]),cluster_se=float(se[0]),
                                 low=float(lo[0]),high=float(hi[0])))
            assert_ok(np.max(abs(out[0]-out[1]-out[2]))<1e-8 and
                      np.max(abs(out[2]-out[3]-out[4]))<1e-8,"Omission slope closure")
    return meta,rows

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--source",type=Path);ap.add_argument("--out",type=Path)
    ap.add_argument("--self-test",action="store_true")
    a=ap.parse_args();flora_test();partition_test()
    if a.self_test:return
    s,M,n,elig,coords,pn,support,counts=qualify(a.source)
    env,complete=env_grid(a.source/"ECOLOGY.zip",coords)
    geo,_=load_signed(a.source/"GEO.zip",GEO_SHA,GEO_CSV,"output_sha256")
    assert_ok(len(geo)==18577,"Geography frame drift")
    elev=coords[["grid_x","grid_y"]].merge(
        geo[["grid_x","grid_y","sampled_land_median_elevation_m"]],
        on=["grid_x","grid_y"],how="left",validate="one_to_one").sampled_land_median_elevation_m.to_numpy(float)
    ix=pd.MultiIndex.from_frame(coords[["grid_x","grid_y"]])
    parent_n=pn.reindex(ix,fill_value=0).to_numpy()
    ref=dict(common_native_keys=686,common_native_incidences=141155,eligible_parent_cells=1147)
    # Exact prior analysis function; do not tune scale or palette on Baseflor.
    meta,rows,tests=analyze(s,M,coords,parent_n,env,elev,complete,TAG,ref)
    assert_ok(len(rows)==120 and len(tests)==12,"Primary/sensitivity family incomplete")
    valid=elig[complete[elig]&np.isfinite(elev[elig])]
    complete_counts={str(z):int((coords.zone.to_numpy()[valid]==z).sum()) for z in ZONES}
    ometa,orows=omission(s,M,n,elig,coords,env,elev,complete)
    a.out.mkdir(parents=True,exist_ok=False)
    for name,rr in [("slopes",rows),("null_tests",tests),("omission_meta",ometa),("omission_white",orows)]:
        pd.DataFrame(rr).to_csv(a.out/(name+".csv"),index=False)
    receipt=dict(status="COMPLETE_BASEFLOR_LOCAL_MOISTURE",primary=TAG+"/within500/Holm4",
                 meta=meta,qualified_identity_replay=True,qualification_archive_byte_verified=True,
                 original_tree_recomputed=False,global_six_sector_gate="HOLD_UNCHANGED",
                 BHL_disjoint_names_and_mapped_ids=True,independent_distribution_source=False,
                 class_counts=support["class_counts"],eligible_cells_by_zone=counts,
                 complete_cells_by_zone=complete_counts,omission=ometa,
                 predictors=PREDICTORS,draws=DRAWS,seed=SEED,paired_label_permutation=True,
                 sources={x:digest(a.source/x) for x in
                          ("GBIF.zip","ENV.zip","ECOLOGY.zip","GEO.zip","BHL.csv.gz","TDWG3.geojson",
                           "baseflor.xlsx","qualification.zip")},
                 files_sha256={f.name:digest(f) for f in sorted(a.out.glob("*.csv"))})
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    for spec in ("within500","within1000","pooled"):
        print("MOIS_BASEFLOR_MOISTURE_SLOPES",json.dumps([r for r in rows if r["spec"]==spec],allow_nan=False),flush=True)
    print("MOIS_BASEFLOR_MOISTURE_TESTS",json.dumps(tests,allow_nan=False),flush=True)
    print("MOIS_BASEFLOR_MOISTURE_OMISSION",json.dumps(orows,allow_nan=False),flush=True)
    print("MOIS_BASEFLOR_MOISTURE_COMPLETE",json.dumps(receipt,allow_nan=False),flush=True)

if __name__=="__main__":main()
