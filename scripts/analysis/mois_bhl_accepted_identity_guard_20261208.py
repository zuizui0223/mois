#!/usr/bin/env python3
"""Audit accepted-identity overlap in the completed MOIS BHL sector transfer.

Only training exclusions change. Replay the 46 frozen source-key sector loss
rows before interpreting any alternative. Guard A excludes accepted identities
present in the matched target pool; guard B uses the entire parent native pool.
No labels, target memberships, species weights, or palette are changed.
Fixed-loss spatial resampling is conditional, not refitted or independent-fold
uncertainty. No source catalogue corrections are performed.
"""
from __future__ import annotations
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scripts.analysis.mois_independent_bhl_matched_turnover_20261206 import (
    BHL_SHA, PALETTE, PHOTO, source_data, external_sets, digest, assert_ok,
    get_wcvp_source, match_gbif_to_wcvp,
)

OLD = Path("results/mois_independent_bhl_matched_turnover_20261206")
RECEIPT_SHA = "61af486161b3e132f05e62f00e0dbd2d9e4502b1081b1c6b68d0392463e2de37"
DESIGNS = ("source_key", "matched_identity", "parent_identity")
SOURCES = ("photo", "external")
B = 9999
SEED = 20261208

def guard_masks(target, ids, parent_ids):
    target = np.asarray(target, bool)
    ids = np.asarray(ids, str)
    original = ~target
    matched = original & ~np.isin(ids, ids[target])
    parent = original & ~np.isin(ids, list(parent_ids))
    assert_ok(set(ids[target]).issubset(parent_ids), "Matched identities absent from parent sector")
    assert_ok(np.all(~parent | matched) and np.all(~matched | original), "Guard nesting failed")
    assert_ok(not set(ids[matched]) & set(ids[target]), "Matched identity overlap")
    assert_ok(not set(ids[parent]) & set(parent_ids), "Parent identity overlap")
    return dict(zip(DESIGNS, (original, matched, parent)))

def losses(A, Y, g, train, target_keys):
    # Exact original training-only priors, including fallback.
    assert_ok(train.any(), "Empty training pool")
    prior=(Y[train].sum(axis=0)+.5)/(int(train.sum())+2.)
    means=np.tile(prior,(len(g),1))
    for gg in np.unique(g[train]):
        tr=train & (g==gg)
        te=target_keys & (g==gg)
        means[te]=(Y[tr].sum(axis=0)+5*prior)/(int(tr.sum())+5.)
    observed=A@Y
    pred=A@means
    return np.column_stack((((observed-prior)**2).mean(axis=1),
                            ((observed-pred)**2).mean(axis=1)))

def fixed_loss_summary(cell_losses, coords, eligible):
    # Same block draws for both label sources and all three guards.
    # Spatial blocks are 5x5 projected cells, split by coarse sector.
    k=coords.iloc[eligible].copy()
    k["bx"]=k.grid_x//5
    k["by"]=k.grid_y//5
    blocks,keys=pd.factorize(pd.MultiIndex.from_frame(k[["zone","bx","by"]]),sort=True)
    arr=np.zeros((len(keys),len(DESIGNS),len(SOURCES),2))
    np.add.at(arr,blocks,cell_losses)
    totals=arr.sum(axis=0)
    observed=1-totals[:,:,1]/totals[:,:,0]
    rng=np.random.default_rng(SEED)
    sim=np.zeros((B,len(DESIGNS),len(SOURCES),2))
    for z in range(6):
        indices=np.flatnonzero(np.asarray(keys.get_level_values(0))==z)
        if len(indices)==0: continue
        # Multinomial block resampling within sector; one shared draw per block.
        weights=rng.multinomial(len(indices),np.full(len(indices),1/len(indices)),size=B)
        sim+=np.einsum("bi,idsl->bdsl",weights,arr[indices],optimize=True)
    gain=1-sim[:,:,:,1]/sim[:,:,:,0]
    rows=[]
    for d,design in enumerate(DESIGNS):
        for j,source in enumerate(SOURCES):
            delta=gain[:,d,j]-gain[:,0,j]
            rows.append({"design":design,"label_source":source,
                         "cells":len(eligible),"blocks":len(keys),
                         "pooled_global_mse":float(totals[d,j,0]/len(eligible)),
                         "pooled_genus_mse":float(totals[d,j,1]/len(eligible)),
                         "gain":float(observed[d,j]),
                         "fixed_loss_lo":float(np.quantile(gain[:,d,j],.025)),
                         "fixed_loss_hi":float(np.quantile(gain[:,d,j],.975)),
                         "delta_vs_original":float(observed[d,j]-observed[0,j]),
                         "delta_lo":float(np.quantile(delta,.025)),
                         "delta_hi":float(np.quantile(delta,.975))})
    return rows

def audit(sp,p,coords,parent_n,ext,ids_by_key,parent_sectors,tag,min_n,ref):
    unique=sp.loc[~sp.species.duplicated(keep=False)].copy()
    unique["photo"]=unique.source_hue9.map(PHOTO)
    s=unique.merge(ext,on="species",how="inner",validate="one_to_one")
    s=s.loc[s.external_status.eq("single") & s.photo.notna() & s.key.isin(set(p.specieskey))].sort_values("key").reset_index(drop=True)
    q=p.loc[p.specieskey.isin(s.key)].merge(coords,on=["grid_x","grid_y"],validate="many_to_one")
    ix=pd.MultiIndex.from_frame(coords[["grid_x","grid_y"]])
    ii=ix.get_indexer(pd.MultiIndex.from_frame(q[["grid_x","grid_y"]]))
    jj=pd.Index(s.key).get_indexer(q.specieskey)
    assert_ok((ii>=0).all() and (jj>=0).all(),"Membership indexing failed")
    M=sparse.csr_matrix((np.ones(len(ii)),(ii,jj)),shape=(len(coords),len(s)))
    assert_ok(M.nnz==len(q),"Duplicate matched incidences")
    n=np.asarray(M.sum(axis=1)).ravel()
    eligible=np.flatnonzero((n>=min_n)&(parent_n.reindex(ix,fill_value=0).to_numpy()>=100))
    A=(sparse.diags(1/np.maximum(n,1))@M).tocsr()
    zone=coords.zone.to_numpy(int)
    zcount=np.column_stack([np.asarray(M[zone==z].sum(axis=0)).ravel() for z in range(6)])
    ids=ids_by_key.reindex(s.key).to_numpy(str)
    assert_ok(len(ids)==len(s) and all(x not in ("","nan","None","<NA>") for x in ids),"Missing accepted identity")
    g=s.genus.to_numpy(str)
    Y={name:np.eye(4)[[PALETTE.index(a) for a in s[name]]] for name in SOURCES}
    idcounts=pd.Series(ids).value_counts()
    meta={"cohort":tag,"matched_keys":len(s),"matched_incidences":M.nnz,
          "accepted_identities":len(idcounts),"multiple_key_identities":int((idcounts>1).sum()),
          "keys_in_multiple_key_identities":int(idcounts[idcounts>1].sum()),
          "eligible_cells":len(eligible)}
    for name in SOURCES:
        meta[name+"_discordant_multiple_key_ids"]=int(pd.DataFrame({"id":ids,"hue":s[name]}).groupby("id").hue.nunique().gt(1).sum())
    original=pd.read_csv(OLD/f"{tag}_transfer.csv")
    original=original.set_index(["zone","label_source"])
    meta["expected_cells"]=int(ref["eligible_parent_cells"])
    assert_ok(len(s)==ref["common_native_keys"] and M.nnz==ref["common_native_incidences"] and len(eligible)==ref["eligible_parent_cells"],"Cohort replay failed")
    rows=[]; overlaps=[]; errors=[]
    cell_losses=np.full((len(eligible),len(DESIGNS),len(SOURCES),2),np.nan)
    for z in range(6):
        eligible_local=np.flatnonzero(zone[eligible]==z)
        target=eligible[eligible_local]
        test=zcount[:,z]>0
        if not len(target): continue
        masks=guard_masks(test,ids,parent_sectors[z])
        orig=masks["source_key"]
        assert_ok(A[target][:,orig].nnz==0,"Source-key overlap")
        shared=set(ids[orig]) & set(ids[test])
        parent_overlap=set(ids[orig]) & parent_sectors[z]
        overlaps.append({"cohort":tag,"zone":z,"cells":len(target),
                         "test_keys":int(test.sum()),"test_identities":len(set(ids[test])),
                         "matched_overlap_identities":len(shared),
                         "affected_test_keys":int((test & np.isin(ids,list(shared))).sum()),
                         "affected_eligible_target_cells":int(np.asarray(M[target][:,test & np.isin(ids,list(shared))].sum(axis=1)).ravel().__gt__(0).sum()),
                         "original_train_keys":int(orig.sum()),
                         "matched_guard_excluded":int((orig & ~masks["matched_identity"]).sum()),
                         "parent_guard_excluded":int((orig & ~masks["parent_identity"]).sum()),
                         "parent_overlap_identities":len(parent_overlap)})
        for d,design in enumerate(DESIGNS):
            train=masks[design]
            assert_ok(train.any(),"Guard exhausted training")
            assert_ok(A[target][:,train].nnz==0,"Source-key overlap after guard")
            for j,name in enumerate(SOURCES):
                loss=losses(A[target],Y[name],g,train,test)
                cell_losses[eligible_local,d,j]=loss
                base,mse=loss.mean(axis=0)
                r={"cohort":tag,"design":design,"zone":z,"label_source":name,
                   "cells":len(target),"train_keys":int(train.sum()),"train_identities":len(set(ids[train])),
                   "test_keys":int(test.sum()),
                   "test_keys_with_training_congener":int(np.isin(g[test],g[train]).sum()),
                   "global_mse":float(base),"genus_mse":float(mse),
                   "relative_gain":float(1-mse/base)}
                if d==0:
                    old=original.loc[(z,name)]
                    for field in ("cells","train_keys","test_keys","test_keys_with_training_congener"):
                        assert_ok(r[field]==old[field],"Original "+field+" replay failed")
                    for field in ("global_mse","genus_mse","relative_gain"):
                        err=abs(r[field]-old[field])
                        assert_ok(err<1e-11,"Original "+field+" replay failed")
                        errors.append(float(err))
                rows.append(r)
    assert_ok(len(errors)==3*len(original) and np.isfinite(cell_losses).all(),"Original rows not fully replayed")
    pooled=fixed_loss_summary(cell_losses,coords,eligible)
    for r in pooled:
        r["cohort"]=tag
        r["improved_sectors"]=sum(x["relative_gain"]>0 for x in rows if x["design"]==r["design"] and x["label_source"]==r["label_source"])
        r["eligible_sectors"]=len(overlaps)
    meta["original_replay_rows"]=len(original)
    meta["max_replay_error"]=max(errors)
    return meta,overlaps,rows,pooled

def self_test():
    ids=np.array(["a","a","b","c","d"])
    m=guard_masks([1,0,0,0,0],ids,{"a","c"})
    assert m["source_key"].tolist()==[False,True,True,True,True]
    assert m["matched_identity"].tolist()==[False,False,True,True,True]
    assert m["parent_identity"].tolist()==[False,False,True,False,True]
    Y=np.eye(4)[[0,1,2]]
    A=sparse.csr_matrix([[1.,0.,0.]])
    x=losses(A,Y,np.array(["G","G","H"]),np.array([False,True,True]),np.array([True,False,False]))
    assert x.shape==(1,2) and np.isfinite(x).all()
    print("ACCEPTED_IDENTITY_SELF_TEST_PASS",flush=True)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--source",type=Path)
    ap.add_argument("--out",type=Path)
    ap.add_argument("--self-test",action="store_true")
    a=ap.parse_args(); self_test()
    if a.self_test:return
    assert_ok(digest(OLD/"receipt.json")==RECEIPT_SHA,"Frozen prior receipt changed")
    ref=json.loads((OLD/"receipt.json").read_text())
    for f,h in ref["output_sha256"].items():
        assert_ok(digest(OLD/f)==h,"Frozen aggregate changed: "+f)
    assert_ok(digest(a.source/"BHL.csv.gz")==BHL_SHA,"BHL source drift")
    evidence=pd.read_csv(a.source/"BHL.csv.gz",dtype=str,keep_default_na=False)
    assert_ok(len(evidence)==27095 and evidence.source_provider.eq("nhm_adept_bhl_2026").all(),"Source row drift")
    evidence=evidence.loc[evidence.trait_name.eq("flower_primary_color")]
    assert_ok(len(evidence)==21712,"Colour evidence drift")
    sp,p,coords,parent_n=source_data(a.source)
    nm,_,_=get_wcvp_source(a.source/"WCVP")
    identity=match_gbif_to_wcvp(sp,nm).set_index("key").wcvp_accepted_plant_name_id
    parent=p.merge(coords,on=["grid_x","grid_y"],validate="many_to_one")
    parent["accepted_id"]=parent.specieskey.map(identity)
    assert_ok(parent.accepted_id.notna().all() and parent.accepted_id.ne("").all(),"Parent native identities missing")
    parent_sectors={z:set(parent.loc[parent.zone.eq(z),"accepted_id"]) for z in range(6)}
    parent_key_ids=parent[["specieskey","accepted_id"]].drop_duplicates()
    assert_ok(len(parent_key_ids)==34781 and parent_key_ids.specieskey.is_unique,"Parent identity grain changed")
    metas=[]; overlaps=[]; sectors=[]; pooled=[]
    for name,fields in [("explicit_perianth",{"petal","corolla"}),("include_generic_flower",{"petal","corolla","flower"})]:
        ext,_=external_sets(evidence,fields)
        for threshold in (20,50):
            tag=f"{name}_{threshold}"
            m,o,r,s=audit(sp,p,coords,parent_n,ext,identity,parent_sectors,tag,threshold,ref["cohorts"][name]["thresholds"][str(threshold)])
            metas.append(m);overlaps.extend(o);sectors.extend(r);pooled.extend(s)
    assert_ok(sum(m["original_replay_rows"] for m in metas)==46,"Unexpected replay rows")
    a.out.mkdir(parents=True,exist_ok=False)
    for name,rows in [("cohorts",metas),("overlap",overlaps),("sector_losses",sectors),("pooled",pooled)]:
        pd.DataFrame(rows).to_csv(a.out/f"{name}.csv",index=False)
    report={"status":"COMPLETE_ACCEPTED_IDENTITY_GUARD","original_replay_rows":46,
            "max_original_replay_error":max(x["max_replay_error"] for x in metas),
            "parent_keys":len(parent_key_ids),"parent_accepted_ids":int(parent_key_ids.accepted_id.nunique()),
            "cohorts":metas,"overlaps":overlaps,"pooled":pooled,
            "resampling":{"draws":B,"seed":SEED,"unit":"fixed cell losses in 500-km projected blocks within sector; shared draws across designs and sources","refits":False,"independent_fold_interval":False},
            "source_labels_changed":False,"target_membership_changed":False,
            "files_sha256":{f.name:digest(f) for f in sorted(a.out.glob("*.csv"))}}
    (a.out/"receipt.json").write_text(json.dumps(report,indent=2,sort_keys=True,default=int)+"\n")
    print("MOIS_BHL_IDENTITY_GUARD_RESULT",json.dumps(report,sort_keys=True,default=int),flush=True)

if __name__=="__main__":main()
