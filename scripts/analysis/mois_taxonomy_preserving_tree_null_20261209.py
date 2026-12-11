#!/usr/bin/env python3
"""Fixed taxonomy-preserving tip permutation controls of signed transfer.
Replay the original strict donor task. Keep labels, occurrence memberships,
taxonomy, folds, penalty, tree and edge targets fixed. Reassign tree positions
within family x genus, or exchange whole equal-size genus blocks within family.
The latter also shuffles species within each block. Neither changes the
unlabelled tree topology or branch lengths. These are conditional association
nulls, not random evolutionary histories or independent geographic replication.
"""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import cho_factor,cho_solve
from scipy.spatial import cKDTree
from scripts.analysis.mois_signed_lineage_transfer_20261209 import (
 memberships,edge_features,folds,PRIOR,BRANCH,REPS,K,SLICES,RIDGE,GUARD,
 read_tree,paths_for,BHL_SHA,PALETTE,PHOTO,source_data,external_sets,digest,assert_ok,
 labels,kernels,normalized_kernels,constrain,label_fit,get_wcvp_source,match_gbif_to_wcvp,
 guard_masks)

PREV=Path("results/source_receipts/mois_signed_lineage_transfer_20261209_log_receipt.json")
NULLS=("within_genus_family","equal_size_genus_blocks")
NREP=199
SEED=20261209
MODELS=("taxonomy","taxonomy_scaled","taxonomy_phylogeny")
SUPPORTS=("all_pairs","common_anchors")

def groups(s):
    g=s.genus.to_numpy(str);f=s.family.to_numpy(str)
    strata=pd.DataFrame({"family":f,"genus":g})
    blocks=[np.asarray(idx,int) for idx in strata.groupby(["family","genus"],sort=True).indices.values()]
    sizegroups={}
    for ix in blocks:
        sizegroups.setdefault((f[ix[0]],len(ix)),[]).append(ix)
    # If a source genus occurs in multiple TPL families, keep its entire
    # source-genus identity partition unchanged by making those blocks fixed
    # in the block exchange; strict within-block shuffles are still allowed.
    split=set(strata.groupby("genus").family.nunique().loc[lambda z:z>1].index)
    exchanges=[[b for b in v if g[b[0]] not in split] for v in sizegroups.values()]
    exchanges=[v for v in exchanges if len(v)>1]
    return g,f,blocks,exchanges,split

def permute(rng,n,blocks,exchanges,mode):
    p=np.arange(n)
    for b in blocks:
        p[b]=rng.permutation(b)
    if mode=="equal_size_genus_blocks":
        for v in exchanges:
            order=rng.permutation(len(v))
            for i,b in enumerate(v):
                p[b]=rng.permutation(v[order[i]])
    return p

def check_perm(p,g,f):
    assert_ok(np.array_equal(np.sort(p),np.arange(len(p))),"Not a permutation")
    assert_ok(np.array_equal(f[p],f),"Family membership changed")
    # Equivalence relations for genus labels must be identical; genus names
    # at tree positions may change as whole blocks, not their partition.
    a=pd.DataFrame({"from":g,"to":g[p]}).drop_duplicates()
    assert_ok(a["from"].is_unique and a["to"].is_unique,"Genus partition changed")

def prepare_fold(t,Y,D,te,cap,base):
    n=len(t)
    # Dual of original centered training-species ridge in tip covariance.
    # X=H R; solve (H K_tt H + n*lambda I) alpha = H Y_t.
    y=Y[t]-Y[t].mean(axis=0)
    return {"t":t,"n":n,"y":y,"D":D[te],"cap":cap[te],"base":base,"te":te}

def scale(K,t):
    a=K[np.ix_(t,t)]
    v=float(np.trace(a)/len(t)-a.mean())
    assert_ok(v>1e-12,"Zero kernel variance")
    return v

def predict(C,fd):
    t=fd["t"];n=fd["n"]
    A=C[np.ix_(t,t)]
    a=A.mean(axis=0)
    A=A-a[:,None]-a[None,:]+a.mean()
    A=(A+A.T)/2
    A.flat[::n+1]+=n*RIDGE
    alpha=cho_solve(cho_factor(A,lower=True,check_finite=False),fd["y"],check_finite=False)
    alpha-=alpha.mean(axis=0)
    beta=C[:,t]@alpha
    return constrain(fd["D"]@beta,fd["cap"])

def losses(pred,Y):
    return np.column_stack([((pred[:,sl]-Y[:,sl])**2).mean(axis=1) for sl in SLICES.values()])

def holm(ps):
    ps=np.asarray(ps,float);o=np.argsort(ps);z=np.empty(len(ps))
    z[o]=np.minimum(1,np.maximum.accumulate(ps[o]*(len(ps)-np.arange(len(ps)))))
    return z

def self_test():
    rng=np.random.default_rng(17);n=24
    s=pd.DataFrame({"genus":np.repeat(["a","b","c","d","e","f"],4),
                    "family":np.repeat(["A","B"],12)})
    g,f,bs,ex,split=groups(s)
    for mode in NULLS:
        for _ in range(10):check_perm(permute(rng,n,bs,ex,mode),g,f)
    D=rng.normal(size=(5,n));D-=D.mean(axis=1,keepdims=True)
    Y=np.column_stack([np.eye(K[r])[rng.integers(K[r],size=n)] for r in REPS])
    t=np.r_[6:12,18:24];test=np.arange(5);mask=np.isin(np.arange(n),t)
    D[:,t]=0;D[:,~mask]-=D[:,~mask].mean(axis=1,keepdims=True)
    A=rng.normal(size=(n,8))
    C={"species":np.eye(n),"genus":(g[:,None]==g).astype(float),
       "family":(f[:,None]==f).astype(float),"branch":A@A.T+.1*np.eye(n)}
    ori,_=label_fit(D,Y,mask,test,C,np.abs(D).sum(axis=1)/2)
    fd=prepare_fold(t,Y,D,test,np.abs(D).sum(axis=1)/2,None)
    tax=sum(C[k]/scale(C[k],t) for k in ("species","genus","family"))
    real=tax+C["branch"]/scale(C["branch"],t)
    d=predict(real,fd)
    assert_ok(np.max(abs(d-ori[:,5]))<1e-10,"Dual replay failed")
    Y2=Y.copy();Y2[~mask]=rng.normal(size=Y2[~mask].shape)
    f2=prepare_fold(t,Y2,D,test,np.abs(D).sum(axis=1)/2,None)
    assert_ok(np.array_equal(d,predict(real,f2)),"Target labels leaked")
    assert_ok(np.allclose(holm([.01,.04,.02]),[.03,.04,.04]),"Holm test")
    print("TREE_NULL_SELF_TEST_PASS",flush=True)

def run_cohort(s,p,coords,parent_n,P,w,tag,old,prior,parent,ids,prev):
    y=labels(s);e,xy,meta=edge_features(s,p,coords,parent_n,P,w,y,tag,prior,old)
    M,n,elig,A=memberships(s,p,coords,parent_n)
    ii=e.i.to_numpy(int);jj=e.j.to_numpy(int);D=(A[ii]-A[jj]).toarray()
    Ytip=np.column_stack([np.eye(K[rep])[y[rep]] for rep in REPS]);Y=D@Ytip
    cap=e.species_tv.to_numpy();C=kernels(s,P,w)
    g,f,bs,ex,split=groups(s);N=len(s)
    # Genus/family identity matrices in original predictor remain unchanged.
    G=C["genus"];F=C["family"];branch=C["branch"]
    zone=coords.zone.to_numpy(int)
    accepted=ids.reindex(s.key).to_numpy(str)
    assert_ok(len(set(accepted))==N and all(v not in ("","nan","None","<NA>") for v in accepted),"Accepted IDs")
    zcounts=np.column_stack([np.asarray(M[zone==z].sum(axis=0)).ravel() for z in range(6)])
    parent_by_cell=parent.groupby("cell")["id"].agg(lambda a:set(a))
    parent_by_sector={z:set(parent.loc[parent.zone==z,"id"]) for z in range(6)}
    fds=[];foldmeta=[]
    for z,tr,te in folds(e,xy,GUARD):
        target=np.unique(np.r_[ii[te],jj[te]])
        pos=xy[target];rep=np.concatenate([pos,pos+[348,0],pos-[348,0]])
        near=cKDTree(rep).query(xy,p=np.inf)[0]<=GUARD
        banned=set(parent_by_sector[z])
        for cell in np.flatnonzero(near):
            if cell in parent_by_cell.index:banned.update(parent_by_cell.loc[cell])
        train=guard_masks(zcounts[:,z]>0,accepted,banned)["parent_identity"]
        assert_ok(not np.isin(accepted[train],list(banned)).any(),"Accepted guard leak")
        assert_ok(A[target][:,train].nnz==0,"Training identity in test cell")
        t=np.flatnonzero(train)
        prior_fold=next(x for x in prev["folds"] if x["cohort"]==tag and x["design"]=="species_guard500" and x["zone"]==z)
        assert_ok(len(t)==prior_fold["train_keys"] and len(te)==prior_fold["test_pairs"],"Frozen fold count changed")
        tax=sum(C[k]/scale(C[k],t) for k in ("species","genus","family"))
        fd=prepare_fold(t,Ytip,D,te,cap,tax)
        fds.append(fd);foldmeta.append({"cohort":tag,"zone":int(z),"train_keys":len(t),"test_pairs":len(te)})
    # Every fold uses same permutation per draw; no tuning to test outcomes.
    base=np.full((len(e),3,len(REPS)),np.nan)
    for fd in fds:
        te=fd["te"];tax=fd["base"]
        for j,K0 in enumerate((tax,tax*(4/3),tax+branch/scale(branch,fd["t"]))):
            base[te,j]=losses(predict(K0,fd),Y[te])
    assert_ok(np.isfinite(base).all(),"Incomplete replay")
    masks=[np.ones(len(e),bool),e.anchor.to_numpy(bool)]
    replay=[]
    for supp,mask in zip(SUPPORTS,masks):
        for j,name in enumerate(MODELS):
            for k,rep in enumerate(REPS):
                loss=float(base[mask,j,k].mean())
                orig=next(x for x in prev["direction"] if x["cohort"]==tag and x["design"]=="species_guard500" and x["support"]==supp and x["representation"]==rep and x["model"]==name)
                err=abs(loss-orig["mse"])
                assert_ok(err<1e-10 and int(mask.sum())==orig["pairs"],"Frozen MSE replay failed")
                replay.append({"cohort":tag,"support":supp,"model":name,"representation":rep,"mse":loss,"prior_mse":orig["mse"],"error":err})
    mobility=[];draw_rows=[];summaries=[]
    norm=np.linalg.norm(branch);assert_ok(norm>0,"Zero branch")
    for ni,mode in enumerate(NULLS):
        rng=np.random.default_rng(SEED+ni)
        draws=np.empty((NREP,len(SUPPORTS),len(REPS)))
        perm_hashes=set();moved=[];delta=[];cov_changed=[]
        for k in range(NREP):
            perm=permute(rng,N,bs,ex,mode);check_perm(perm,g,f)
            perm_hashes.add(hashlib.sha256(perm.astype("<i8").tobytes()).hexdigest())
            m=int((perm!=np.arange(N)).sum());moved.append(m)
            Cb=branch[np.ix_(perm,perm)]
            rel=float(np.linalg.norm(Cb-branch)/norm);delta.append(rel)
            # Exact covariance can be invariant under exchange of equal sister
            # tips; report actual mobility, not only shuffled label counts.
            cv=0
            out=np.full((len(e),len(REPS)),np.nan)
            for fd in fds:
                t=fd["t"];te=fd["te"]
                test_idx=np.flatnonzero(np.any(fd["D"]!=0,axis=0))
                oldcross=branch[np.ix_(test_idx,t)]
                newcross=Cb[np.ix_(test_idx,t)]
                cv+=int(np.count_nonzero(abs(oldcross-newcross)>1e-10))
                out[te]=losses(predict(fd["base"]+Cb/scale(Cb,t),fd),Y[te])
            cov_changed.append(cv)
            assert_ok(np.isfinite(out).all(),"Incomplete null prediction")
            for j,mask in enumerate(masks):draws[k,j]=out[mask].mean(axis=0)
            for j,supp in enumerate(SUPPORTS):
                for h,rep in enumerate(REPS):
                    draw_rows.append({"cohort":tag,"null":mode,"draw":k+1,"support":supp,
                        "representation":rep,"mse":float(draws[k,j,h]),"moved_tips":m,
                        "relative_kernel_change":rel,"changed_cross_covariance_entries_sum":cv})
            if (k+1)%50==0:print("NULL_PROGRESS",tag,mode,k+1,flush=True)
        for j,supp in enumerate(SUPPORTS):
            mask=masks[j]
            for h,rep in enumerate(REPS):
                b=float(base[mask,1,h].mean());real=float(base[mask,2,h].mean())
                nn=draws[:,j,h]
                gains=1-nn/b;actual=1-real/b
                # Conservative tie-aware tail; same test set across all draws.
                pvalue=float((1+np.count_nonzero(nn<=real+1e-14))/(NREP+1))
                summaries.append({"cohort":tag,"null":mode,"support":supp,
                   "representation":rep,"pairs":int(mask.sum()),"draws":NREP,
                   "real_mse":real,"baseline_mse":b,"real_gain":actual,
                   "null_mean_gain":float(gains.mean()),"null_sd_gain":float(gains.std(ddof=1)),
                   "null_lo_gain":float(np.quantile(gains,.025)),"null_hi_gain":float(np.quantile(gains,.975)),
                   "excess_gain":float(actual-gains.mean()),"p_lower_loss":pvalue,
                   "null_better_or_equal":int(np.count_nonzero(nn<=real+1e-14))})
        mobility.append({"cohort":tag,"null":mode,"tips":N,"groups":len(bs),
          "singleton_groups":sum(len(b)==1 for b in bs),
          "within_mobile_tips":sum(len(b) for b in bs if len(b)>1),
          "exchangeable_block_tips":sum(len(b) for v in ex for b in v),
          "exchangeable_blocks":sum(len(v) for v in ex),"split_source_genera":len(split),
          "unique_permutations":len(perm_hashes),"mean_moved":float(np.mean(moved)),
          "mean_relative_kernel_change":float(np.mean(delta)),
          "kernel_changed_draws":int(np.count_nonzero(np.array(delta)>1e-12)),
          "cross_covariance_changed_draws":int(np.count_nonzero(cov_changed)),
          "mean_changed_cross_covariance_entries_sum":float(np.mean(cov_changed))})
    return meta,foldmeta,replay,draw_rows,summaries,mobility

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--source",type=Path);ap.add_argument("--out",type=Path);ap.add_argument("--self-test",action="store_true");a=ap.parse_args()
    self_test()
    if a.self_test:return
    prev=json.loads(PREV.read_text())
    assert_ok(prev["status"]=="COMPLETE_SIGNED_LINEAGE_TRANSFER","Previous receipt")
    old=json.loads(PRIOR.read_text())["result"];branch=json.loads(BRANCH.read_text())["result"];old["branch_geographic"]=branch["geographic"]
    assert_ok(digest(a.source/"BHL.csv.gz")==BHL_SHA,"BHL digest")
    ev=pd.read_csv(a.source/"BHL.csv.gz",dtype=str,keep_default_na=False)
    assert_ok(len(ev)==27095 and ev.source_provider.eq("nhm_adept_bhl_2026").all(),"BHL source")
    ev=ev.loc[ev.trait_name.eq("flower_primary_color")];assert_ok(len(ev)==21712,"BHL rows")
    sp,p,coords,parent_n=source_data(a.source);tips,ed=read_tree(a.source)
    nm,_,_=get_wcvp_source(a.source/"WCVP")
    ids=match_gbif_to_wcvp(sp,nm).set_index("key").wcvp_accepted_plant_name_id
    ix=pd.MultiIndex.from_frame(coords[["grid_x","grid_y"]])
    par=p.copy();par["id"]=par.specieskey.map(ids);assert_ok(par.id.notna().all(),"Parent identity")
    par["cell"]=ix.get_indexer(pd.MultiIndex.from_frame(par[["grid_x","grid_y"]]))
    assert_ok((par.cell>=0).all(),"Parent cell")
    par["zone"]=coords.zone.to_numpy()[par.cell.to_numpy()]
    parent=par[["id","cell","zone"]].drop_duplicates()
    metas=[];foldmeta=[];replay=[];draws=[];summaries=[];mobility=[]
    for tag,fields,expected in [("explicit_perianth",{"petal","corolla"},732),("generic_flower",{"petal","corolla","flower"},1149)]:
        ext,_=external_sets(ev,fields)
        s=sp.loc[~sp.species.duplicated(keep=False)].copy();s["photo"]=s.source_hue9.map(PHOTO);s=s.merge(ext,on="species",validate="one_to_one")
        s=s.loc[s.external_status.eq("single")&s.photo.notna()&s.key.isin(set(p.specieskey))]
        s=s.merge(tips[["tip","binomial","family"]],left_on="species",right_on="binomial",validate="one_to_one").sort_values("key").reset_index(drop=True)
        assert_ok(len(s)==expected,"Exact tip support")
        P,w,_=paths_for(s.tip.to_numpy(),ed);ref=next(x for x in old["cohorts"] if x["cohort"]==tag)
        m,f,r,d,z,b=run_cohort(s,p,coords,parent_n,P,w,tag,old,ref,parent,ids,prev)
        metas.append(m);foldmeta.extend(f);replay.extend(r);draws.extend(d);summaries.extend(z);mobility.extend(b)
    # Fixed primary family: 2 cohorts x 2 four-colour sources x 2 nulls.
    # Other representations and anchors are explicitly descriptive.
    prim=[x for x in summaries if x["support"]=="all_pairs" and x["representation"] in ("photo4","external4")]
    assert_ok(len(prim)==8,"Primary test count")
    for x,q in zip(prim,holm([x["p_lower_loss"] for x in prim])):x["p_holm8"]=float(q)
    a.out.mkdir(parents=True,exist_ok=False)
    for name,rows in [("cohorts",metas),("folds",foldmeta),("replay",replay),("null_draws",draws),("summary",summaries),("mobility",mobility)]:
        pd.DataFrame(rows).to_csv(a.out/f"{name}.csv",index=False)
    report={"status":"COMPLETE_TAXONOMY_PRESERVING_TREE_NULL","cohorts":metas,"folds":foldmeta,
            "replay_count":len(replay),"max_replay_error":max(x["error"] for x in replay),"summary":summaries,
            "mobility":mobility,"draws_per_null":NREP,"seed":SEED,"ridge":RIDGE,
            "primary_holm_tests":8,"strict_species_guard":True,"labels_and_memberships_unchanged":True,
            "files_sha256":{f.name:digest(f) for f in sorted(a.out.glob("*.csv"))}}
    (a.out/"receipt.json").write_text(json.dumps(report,indent=2,allow_nan=False,default=int)+"\n")
    print("MOIS_TREE_NULL_RESULT",json.dumps(report,allow_nan=False,default=int),flush=True)
if __name__=="__main__":main()
