#!/usr/bin/env python3
"""One projected tip predictor, four losses, two constrained tree nulls.
Replay first 199 archived signed null losses, then extend to 999 without
tuning. Holm over 32 tests separately per fixed cohort. No independent
geographic validation, causal partition, or equality test of loss ranks.
"""
import argparse,hashlib,io,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scripts.analysis.mois_common_predictor_error_decomposition_20261210 import (
    BHL,BASE,QUAL,PRIOR,BRANCH,SOURCES,WEIGHTS,SEED,GUARD,PALETTE,PHOTO,BHL_SHA,
    source_data,read_tree,paths_for,edge_features,memberships,labels,kernels,
    get_wcvp_source,match_gbif_to_wcvp,guard_masks,external_sets,make_parent,
    reconstruct,edge_frame,verify_archive,scores,simplex,components,pack_metrics,
    digest,assert_ok,scale,K,REPS,SLICES)
from scripts.analysis.mois_taxonomy_preserving_tree_null_20261209 import (
    NULLS,groups,permute,check_perm,holm)
COMMON=Path("results/source_receipts/mois_common_predictor_error_decomposition_20261210_log_receipt.json")
OLDNULL=Path("results/source_receipts/mois_taxonomy_preserving_tree_null_20261209_log_receipt.json")
NREP=999
REPLAY=199
# First four common-predictor metrics, in the exact existing order.
OUTCOMES=("level_mse","signed_mse","sector_mean_bias_mse","centered_level_mse")
TAGS=("explicit_perianth","generic_flower","baseflor_north")
COLS=np.r_[np.arange(SLICES["photo4"].start,SLICES["photo4"].stop),
           np.arange(SLICES["external4"].start,SLICES["external4"].stop)]

def member(path,name):
    with ZipFile(path) as z:
        a=[x for x in z.namelist() if x.rsplit("/",1)[-1]==name]
        assert_ok(len(a)==1,"Missing or duplicate archive member "+name)
        return pd.read_csv(io.BytesIO(z.read(a[0])))

def fold_losses(C,fd,Y):
    raw=scores(C,fd["t"],Y)
    vals=[];clipped=[];invalid=[]
    for j in range(2):
        sl=slice(j*4,j*4+4);p=raw[:,sl]
        x=p[fd["target_tips"]]
        invalid.append(int(((x< -1e-12)|(x>1+1e-12)).any(axis=1).sum()))
        pr=simplex(p)
        # One prediction per endpoint, both tasks derive from it.
        er=fd["A"]@(pr-Y[:,sl]);a=er[fd["i"]];b=er[fd["j"]]
        vals.append(pack_metrics(components(a,b).mean(axis=0))[:4])
        # Historical clipped null replay only, not a competing new predictor.
        rawcell=fd["A"]@p
        d=rawcell[fd["i"]]-rawcell[fd["j"]]
        d-=d.mean(axis=1,keepdims=True)
        tv=abs(d).sum(axis=1)/2
        fac=np.minimum(1.,np.divide(fd["cap"],tv,out=np.ones_like(tv),where=tv>0))
        q=d*fac[:,None]-fd["obs_diff"][:,sl]
        clipped.append(float((q*q).mean()))
    return np.array(vals),np.array(clipped),np.array(invalid)

def aggregate(v,counts):
    # fold x source x metric
    return np.stack([np.average(v,axis=0,weights=counts),v.mean(axis=0)])

def make_folds(s,p,coords,parent_n,parent,ids,ed,e,oldfolds):
    P,w,_=paths_for(s.tip.to_numpy(),ed);C=kernels(s,P,w)
    M,n,elig,A=memberships(s,p,coords,parent_n)
    zone=coords.zone.to_numpy(int);xy=coords[["grid_x","grid_y"]].to_numpy(int)
    ii=e.i.to_numpy(int);jj=e.j.to_numpy(int);accepted=ids.reindex(s.key).to_numpy(str)
    assert_ok(len(set(accepted))==len(s) and all(x not in ("","nan","None","<NA>") for x in accepted),"Accepted IDs")
    y=labels(s);Y=np.column_stack([np.eye(K[r])[y[r]] for r in REPS])[:,COLS]
    zcount=np.column_stack([np.asarray(M[zone==z].sum(axis=0)).ravel() for z in range(6)])
    bycell=parent.groupby("cell")["id"].agg(set);byzone={z:set(parent.loc[parent.zone==z,"id"]) for z in range(6)}
    fds=[];meta=[]
    for z in sorted(set(e.zone)):
        te=np.flatnonzero(e.zone.to_numpy()==z);target=np.unique(np.r_[ii[te],jj[te]])
        pos=xy[target];rep=np.concatenate([pos,pos+[348,0],pos-[348,0]])
        near=cKDTree(rep).query(xy,p=np.inf)[0]<=GUARD
        banned=set(byzone[z])
        for c in np.flatnonzero(near):
            if c in bycell.index:banned.update(bycell.loc[c])
        train=guard_masks(zcount[:,z]>0,accepted,banned)["parent_identity"];t=np.flatnonzero(train)
        old=next(x for x in oldfolds if x["zone"]==z)
        assert_ok(len(t)==old["train_keys"] and len(te)==old["pairs"] and len(target)==old["endpoint_cells"],"Frozen fold counts")
        assert_ok(A[target][:,train].nnz==0 and not set(accepted[train])&banned,"Donor leak")
        at=A[target];idx=pd.Index(target);i=idx.get_indexer(ii[te]);j=idx.get_indexer(jj[te])
        assert_ok((i>=0).all() and (j>=0).all(),"Endpoint map")
        D=(at[i]-at[j]).tocsr();cap=np.asarray(abs(D).sum(axis=1)).ravel()/2
        tax=sum(C[k]/scale(C[k],t) for k in ("species","genus","family"))
        fds.append({"zone":int(z),"t":t,"A":at,"i":i,"j":j,"cap":cap,"tax":tax,
                    "obs_diff":D@Y,"target_tips":np.flatnonzero(np.asarray(M[target].sum(axis=0)).ravel()>0),"pairs":len(te)})
        meta.append({"zone":int(z),"train_keys":len(t),"pairs":len(te),"endpoint_cells":len(target)})
    return C,Y,fds,meta

def run_cohort(s,p,coords,parent_n,parent,ids,ed,e,tag,meta,previous,old_draw):
    C,Y,fds,foldmeta=make_folds(s,p,coords,parent_n,parent,ids,ed,e,previous["folds"])
    counts=np.array([fd["pairs"] for fd in fds]);branch=C["branch"]
    real=np.empty((2,len(fds),2,4));clipped_real=np.empty((2,len(fds),2))
    for i,fd in enumerate(fds):
        for j,cov in enumerate((fd["tax"]*(4/3),fd["tax"]+branch/scale(branch,fd["t"]))):
            v,q,b=fold_losses(cov,fd,Y);real[j,i]=v;clipped_real[j,i]=q
            assert_ok(not b.any(),"Previous real target simplex scores invalid")
    ra=np.stack([aggregate(v,counts) for v in real])
    # model x weighting x source x outcome
    replay=[]
    for j,model in enumerate(("taxonomy_scaled","taxonomy_phylogeny")):
        for w,weight in enumerate(WEIGHTS):
            for k,rep in enumerate(SOURCES):
                ref=next(x for x in previous["metrics"] if x["mode"]=="simplex" and x["model"]==model and x["weighting"]==weight and x["representation"]==rep)
                for h,key in enumerate(OUTCOMES):
                    err=abs(ra[j,w,k,h]-ref[key]);assert_ok(err<1e-10,"Common predictor loss replay")
                    replay.append(err)
    assert_ok(len(replay)==32,"Replay count")
    g,f,blocks,ex,split=groups(s);N=len(s)
    norm=np.linalg.norm(branch)
    rows=[];drawrows=[];mob=[];sectorrows=[];old_errors=[]
    for ni,mode in enumerate(NULLS):
        rng=np.random.default_rng(SEED+ni);hashes=set();moves=[];change=[];invalid=[]
        arr=np.empty((NREP,2,2,4));sector=np.empty((NREP,len(fds),2,4))
        for k in range(NREP):
            perm=permute(rng,N,blocks,ex,mode);check_perm(perm,g,f)
            hashes.add(hashlib.sha256(perm.astype("<i8").tobytes()).hexdigest())
            moves.append(int((perm!=np.arange(N)).sum()))
            cb=branch[np.ix_(perm,perm)]
            change.append(float(np.linalg.norm(cb-branch)/norm))
            vals=[];old=[];bad=0
            for fd in fds:
                v,q,b=fold_losses(fd["tax"]+cb/scale(cb,fd["t"]),fd,Y)
                vals.append(v);old.append(q);bad+=int(b.sum())
            vals=np.array(vals);old=np.array(old);invalid.append(bad)
            sector[k]=vals;arr[k]=aggregate(vals,counts)
            if k<REPLAY:
                for wi,w in enumerate(WEIGHTS):
                    if tag!="baseflor_north" and w!="pooled_edges":continue
                    v=np.average(old,axis=0,weights=counts if w=="pooled_edges" else None)
                    for j,rep in enumerate(SOURCES):
                        q=old_draw.loc[(old_draw["null"]==mode)&(old_draw.draw==k+1)&(old_draw.representation==rep)]
                        if tag=="baseflor_north":q=q.loc[q.weighting==w]
                        else:q=q.loc[(q.cohort==tag)&(q.support=="all_pairs")]
                        assert_ok(len(q)==1,"Archived null row")
                        err=abs(float(q.mse.iloc[0])-v[j]);assert_ok(err<1e-10,"Archived signed null replay")
                        old_errors.append(err)
            for wi,w in enumerate(WEIGHTS):
                for j,rep in enumerate(SOURCES):
                    drawrows.append({"cohort":tag,"null":mode,"draw":k+1,"weighting":w,"representation":rep,
                        **dict(zip(OUTCOMES,map(float,arr[k,wi,j]))),"invalid_target_tip_source_fold_count":bad})
            if (k+1)%200==0:print("TREE_PARTITION_PROGRESS",tag,mode,k+1,flush=True)
        assert_ok(len(hashes)>1 and max(change)>1e-12,"Immobile null")
        for wi,w in enumerate(WEIGHTS):
            for j,rep in enumerate(SOURCES):
                for h,key in enumerate(OUTCOMES):
                    b=float(ra[0,wi,j,h]);r=float(ra[1,wi,j,h]);v=arr[:,wi,j,h]
                    assert_ok(b>1e-14 and np.isfinite(v).all(),"Loss denominator")
                    gains=1-v/b;actual=1-r/b;n=int((v<=r+1e-14).sum())
                    rows.append({"cohort":tag,"null":mode,"weighting":w,"representation":rep,"outcome":key,
                      "pairs":int(counts.sum()),"draws":NREP,"baseline_mse":b,"real_mse":r,"real_gain":actual,
                      "null_mean_gain":float(gains.mean()),"null_lo_gain":float(np.quantile(gains,.025)),
                      "null_hi_gain":float(np.quantile(gains,.975)),"excess_gain":float(actual-gains.mean()),
                      "null_better_or_equal":n,"p_raw":(1+n)/(NREP+1)})
        # Descriptive regional diagnostics; no sector-level tests.
        for h,fd in enumerate(fds):
            for j,rep in enumerate(SOURCES):
                for q,key in enumerate(OUTCOMES):
                    b=float(real[0,h,j,q]);r=float(real[1,h,j,q]);v=sector[:,h,j,q]
                    sectorrows.append({"cohort":tag,"null":mode,"zone":fd["zone"],"representation":rep,"outcome":key,
                      "pairs":fd["pairs"],"baseline_mse":b,"real_mse":r,"null_mean_mse":float(v.mean()),
                      "real_minus_null_mse":r-float(v.mean())})
        mob.append({"cohort":tag,"null":mode,"unique_permutations":len(hashes),"mean_moved":float(np.mean(moves)),
            "mean_relative_kernel_change":float(np.mean(change)),"changed_kernel_draws":int(np.count_nonzero(np.array(change)>1e-12)),
            "draws_with_invalid_target_scores":int(np.count_nonzero(invalid)),"max_invalid_target_tip_source_fold_count":max(invalid)})
    assert_ok(len(rows)==32,"Primary cohort family")
    for x,q in zip(rows,holm([x["p_raw"] for x in rows])):x["p_holm32"]=float(q)
    assert_ok(len(old_errors)==(1592 if tag=="baseflor_north" else 796),"Old draw count")
    meta.update({"cohort":tag,"real_loss_replays":len(replay),"max_real_replay_error":max(replay),
                 "archived_null_loss_replays":len(old_errors),"max_archived_null_replay_error":max(old_errors)})
    for x in foldmeta:x["cohort"]=tag
    return meta,rows,drawrows,mob,sectorrows,foldmeta

def self_test():
    rng=np.random.default_rng(11);N=18;R=rng.normal(size=(N,5));C=R@R.T+np.eye(N)
    Y=np.column_stack([np.eye(4)[rng.integers(4,size=N)] for _ in range(2)])
    t=np.arange(9);A=np.zeros((3,N));A[0,9:12]=1/3;A[1,12:15]=1/3;A[2,15:18]=1/3
    i=np.array([0,0,1]);j=np.array([1,2,2]);fd={"t":t,"A":A,"i":i,"j":j,"cap":np.ones(3),"obs_diff":(A[i]-A[j])@Y,"target_tips":np.arange(9,18)}
    v,q,b=fold_losses(C,fd,Y)
    assert_ok(np.allclose(v[:,0],v[:,2]+v[:,3]),"Bias partition")
    yy=Y.copy();yy[9:]=yy[9:][:,::-1]
    assert_ok(np.array_equal(scores(C,t,Y),scores(C,t,yy)),"Target label leakage")
    x=np.array([[[1.,2.,.5,.5],[3.,4.,1.,2.]],[[2.,3.,1.,1.],[5.,6.,2.,3.]]])
    a=aggregate(x,np.array([1,3]))
    assert_ok(np.allclose(a[0],(x[0]+3*x[1])/4) and np.allclose(a[1],x.mean(axis=0)),"Weighting")
    assert_ok(np.allclose(holm([.01,.04,.02]),[.03,.04,.04]),"Holm")
    print("TREE_PARTITION_SELF_TEST_PASS",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--source",type=Path);ap.add_argument("--out",type=Path);ap.add_argument("--self-test",action="store_true");ap.add_argument("--cohort",choices=TAGS);a=ap.parse_args()
    self_test()
    if a.self_test:return
    assert_ok(a.cohort is not None,"Cohort required")
    common=json.loads(COMMON.read_text());oldnull=json.loads(OLDNULL.read_text());base=json.loads(BASE.read_text())
    assert_ok(common["status"]=="COMPLETE_COMMON_PREDICTOR_DECOMPOSITION","Common receipt")
    verify_archive(a.source/"prior_common.zip",common);verify_archive(a.source/"prior_tree_null.zip",oldnull);verify_archive(a.source/"prior_baseflor.zip",base)
    # Directly use verified archive tables, not rounded or copied summaries.
    previous={"metrics":member(a.source/"prior_common.zip","metrics.csv"),"folds":member(a.source/"prior_common.zip","folds.csv")}
    for k,v in previous.items():previous[k]=v.loc[v.cohort==a.cohort].to_dict("records")
    tag=a.cohort
    if tag=="baseflor_north":
        s,p,coords,parent_n,parent,ids,ed,sup,_=reconstruct(a.source,json.loads(QUAL.read_text()))
        _,_,_,e,_,_,_,_=edge_frame(s,p,coords,parent_n)
        meta={"keys":len(s),"incidences":sup["native_incidences"],"cells":sup["eligible_cells"],"pairs":len(e)}
        old_draw=member(a.source/"prior_baseflor.zip","null_draws.csv")
    else:
        old=json.loads(PRIOR.read_text())["result"];old["branch_geographic"]=json.loads(BRANCH.read_text())["result"]["geographic"]
        assert_ok(digest(a.source/"BHL.csv.gz")==BHL_SHA,"BHL source hash")
        ev=pd.read_csv(a.source/"BHL.csv.gz",dtype=str,keep_default_na=False)
        assert_ok(len(ev)==27095 and ev.source_provider.eq("nhm_adept_bhl_2026").all(),"BHL source")
        ev=ev.loc[ev.trait_name.eq("flower_primary_color")];assert_ok(len(ev)==21712,"BHL rows")
        sp,p,coords,parent_n=source_data(a.source);tips,ed=read_tree(a.source);parent,ids=make_parent(sp,p,coords,a.source)
        fields={"petal","corolla"} if tag=="explicit_perianth" else {"petal","corolla","flower"}
        ext,_=external_sets(ev,fields);s=sp.loc[~sp.species.duplicated(keep=False)].copy();s["photo"]=s.source_hue9.map(PHOTO);s=s.merge(ext,on="species",validate="one_to_one")
        s=s.loc[s.external_status.eq("single")&s.photo.notna()&s.key.isin(set(p.specieskey))]
        s=s.merge(tips[["tip","binomial","family"]],left_on="species",right_on="binomial",validate="one_to_one").sort_values("key").reset_index(drop=True)
        P,w,_=paths_for(s.tip.to_numpy(),ed);ref=next(x for x in old["cohorts"] if x["cohort"]==tag)
        e,xy,meta=edge_features(s,p,coords,parent_n,P,w,labels(s),tag,ref,old)
        old_draw=member(a.source/"prior_tree_null.zip","null_draws.csv")
    ref=next(x for x in common["cohorts"] if x["cohort"]==tag)
    assert_ok(all(meta[k]==ref[k] for k in ("keys","incidences","cells","pairs")),"Frozen support")
    m,r,d,b,z,f=run_cohort(s,p,coords,parent_n,parent,ids,ed,e,tag,meta,previous,old_draw)
    a.out.mkdir(parents=True,exist_ok=False)
    for name,rows in [("cohort",[m]),("summary",r),("null_draws",d),("mobility",b),("sector",z),("folds",f)]:
        pd.DataFrame(rows).to_csv(a.out/f"{name}.csv",index=False)
    report={"status":"COMPLETE_TREE_POSITION_ERROR_PARTITION","cohort":m,"summary":r,"mobility":b,"folds":f,"permutations_per_null":NREP,
        "same_predictor":True,"old_draw_replay":True,"prior_archives_byte_verified":True,"holm_family_per_cohort":32,"global_baseflor_gate":"HOLD_UNCHANGED",
        "files_sha256":{x.name:digest(x) for x in sorted(a.out.glob("*.csv"))}}
    (a.out/"receipt.json").write_text(json.dumps(report,indent=2,allow_nan=False,default=int)+"\n")
    print("MOIS_TREE_PARTITION_RESULT",json.dumps(report,allow_nan=False,default=int),flush=True)
if __name__=="__main__":main()
