#!/usr/bin/env python3
"""Signed colour-composition change on the fixed MOIS exact TPL edge frame.

Two tasks: geographically guarded edge regression; accepted-ID-disjoint
training-species label regression with the same signed edge evaluation.
No fitted intercept for edge differences. Additive, training-normalized
tip kernels compare species identity, genus/family identity, and branch
length mass. Equal-variance taxonomy rescaling controls the added kernel's
overall ridge shrinkage. No test outcomes tune parameters or cohorts.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.linalg import cho_factor,cho_solve,cholesky
from scipy.spatial import cKDTree
from scripts.analysis.mois_phylogenetic_geographic_transfer_20261209 import (
    memberships,group_matrix,edge_features,folds,PRIOR,BRANCH,REPS,K,LAGS,
    read_tree,paths_for,BHL_SHA,PALETTE,PHOTO,source_data,external_sets,digest,assert_ok,
    labels)
from scripts.analysis.mois_independent_bhl_matched_turnover_20261206 import get_wcvp_source,match_gbif_to_wcvp
from scripts.analysis.mois_bhl_accepted_identity_guard_20261208 import guard_masks

PREV=Path("results/source_receipts/mois_phylogenetic_geographic_transfer_20261209_log_receipt.json")
MODELS=("zero","species","taxonomy","phylogeny","taxonomy_scaled","taxonomy_phylogeny")
COMPS=(("zero","taxonomy"),("zero","taxonomy_phylogeny"),("species","taxonomy"),
       ("species","phylogeny"),("taxonomy","taxonomy_phylogeny"),
       ("taxonomy_scaled","taxonomy_phylogeny"))
B=4999
SEED=20261209
RIDGE=.01
GUARD=5
SLICES={}
at=0
for rep in REPS:
    SLICES[rep]=slice(at,at+K[rep]);at+=K[rep]

def kernels(s,P,w):
    n=len(s)
    G=group_matrix(s.genus.to_numpy(str));F=group_matrix(s.family.to_numpy(str))
    return {"species":np.eye(n),"genus":(G@G.T).toarray(),
            "family":(F@F.T).toarray(),
            "branch":(P.T@P.multiply(w[:,None])).toarray()}

def normalized_kernels(C,gram,n):
    # For each base component, E_train ||difference feature||^2 = 1.
    # A constant feature or one with zero support adds nothing.
    out={};scales={}
    for name,k in C.items():
        scale=float(np.sum(k*gram)/n)
        assert_ok(scale>=-1e-10,"Negative kernel trace")
        scales[name]=scale
        out[name]=k/scale if scale>1e-12 else np.zeros_like(k)
    I=out["species"];tax=I+out["genus"]+out["family"]
    # If a component has no variation, match actual nonzero trace totals.
    a=sum(scales[x]>1e-12 for x in ("species","genus","family"))
    b=a+int(scales["branch"]>1e-12)
    assert_ok(scales["species"]>1e-12,"No train difference")
    return {"species":I,"taxonomy":tax,"phylogeny":I+out["branch"],
            "taxonomy_scaled":tax*(b/a),"taxonomy_phylogeny":tax+out["branch"]},scales

def fit_beta(C,gram,xy,n):
    # Prior covariance C is positive definite through the species component.
    # beta=L v; objective mean squared loss + lambda ||v||^2.
    L=cholesky(C,lower=True,check_finite=True)
    H=(L.T@gram@L)/n
    H=(H+H.T)/2
    H.flat[::H.shape[0]+1]+=RIDGE
    b=L.T@xy/n
    v=cho_solve(cho_factor(H,lower=True,check_finite=True),b)
    beta=L@v
    return beta

def constrain(x,cap):
    # Enforce a zero sum separately within each palette and a TV upper bound.
    pred=x.copy()
    for sl in SLICES.values():
        q=pred[:,sl]
        q-=q.mean(axis=1,keepdims=True)
        tv=np.abs(q).sum(axis=1)/2
        factor=np.minimum(1.,np.divide(cap,tv,out=np.ones_like(tv),where=tv>0))
        pred[:,sl]=q*factor[:,None]
        assert_ok(np.max(abs(pred[:,sl].sum(axis=1)))<1e-10,"Predicted composition not closed")
        assert_ok(np.all(np.abs(pred[:,sl]).sum(axis=1)/2<=cap+1e-10),"Invalid signed TV")
    return pred

def edge_fit(D,Y,train,test,C,cap):
    X=D[train]
    gram=X.T@X;xy=X.T@Y[train]
    cs,scale=normalized_kernels(C,gram,len(train))
    preds=[np.zeros((len(test),Y.shape[1]))]
    for m in MODELS[1:]:
        beta=fit_beta(cs[m],gram,xy,len(train))
        preds.append(constrain(D[test]@beta,cap))
    return np.stack(preds,axis=1),scale

def label_fit(D,Ytip,train,test,C,cap):
    # Center the tip features using training species only. Prediction is a
    # linear difference, so the intercept cancels from D @ P.
    t=np.flatnonzero(train);n=len(t);N=len(Ytip)
    assert_ok(n>10,"No training label support")
    R=np.eye(N)[t]
    X=R-R.mean(axis=0)
    target=Ytip[t]-Ytip[t].mean(axis=0)
    gram=X.T@X;xy=X.T@target
    cs,scale=normalized_kernels(C,gram,n)
    preds=[np.zeros((len(test),Ytip.shape[1]))]
    for m in MODELS[1:]:
        beta=fit_beta(cs[m],gram,xy,n)
        preds.append(constrain(D[test]@beta,cap))
    return np.stack(preds,axis=1),scale

def summarize(e,loss,pred,Y,tag,design,support):
    # Fixed prediction loss, two-endpoint projected block multipliers.
    x=e[["bi","bj"]].to_numpy(int);blocks=np.unique(x)
    bi=np.searchsorted(blocks,x[:,0]);bj=np.searchsorted(blocks,x[:,1])
    c,keys=pd.factorize(pd.MultiIndex.from_arrays([np.minimum(bi,bj),np.maximum(bi,bj)]),sort=True)
    a=np.zeros((len(keys),len(MODELS),len(REPS)));np.add.at(a,c,loss)
    u=np.asarray(keys.get_level_values(0));v=np.asarray(keys.get_level_values(1))
    rng=np.random.default_rng(SEED);sums=np.empty((B,len(MODELS),len(REPS)))
    for k in range(0,B,100):
        q=min(B-k,100);weights=rng.exponential(1.,size=(q,len(blocks)))
        W=weights[:,u]*np.where(u[None,:]==v[None,:],1.,weights[:,v])
        sums[k:k+q]=np.einsum("bi,ims->bms",W,a,optimize=True)
    total=loss.sum(axis=0);rows=[];directions=[]
    zones=np.unique(e.zone);zz=e.zone.to_numpy()
    for rep in REPS:
        sl=SLICES[rep];j=REPS.index(rep)
        obs=Y[:,sl]
        nonzero=np.abs(obs)>1e-12
        for m,model in enumerate(MODELS):
            pp=pred[:,m,sl]
            hit=(np.sign(pp)==np.sign(obs))&(np.abs(pp)>1e-12)&nonzero
            directions.append({"cohort":tag,"design":design,"support":support,"representation":rep,
                  "model":model,"pairs":len(e),"mse":float(total[m,j]/len(e)),
                  "nonzero_components":int(nonzero.sum()),"sign_accuracy":float(hit.sum()/nonzero.sum()) if nonzero.any() else None,
                  "predicted_tv_mean":float(np.abs(pp).sum(axis=1).mean()/2),
                  "observed_tv_mean":float(np.abs(obs).sum(axis=1).mean()/2)})
        for base,model in COMPS:
            m=MODELS.index(base);n=MODELS.index(model)
            g=1-total[n,j]/total[m,j]
            sim=1-sums[:,n,j]/sums[:,m,j]
            rows.append({"cohort":tag,"design":design,"support":support,"representation":rep,
               "base":base,"model":model,"pairs":len(e),"blocks":len(blocks),
               "base_mse":float(total[m,j]/len(e)),"model_mse":float(total[n,j]/len(e)),
               "gain":float(g),"fixed_loss_lo":float(np.quantile(sim,.025)),"fixed_loss_hi":float(np.quantile(sim,.975)),
               "sectors":len(zones),"sectors_improved":sum(float(loss[zz==z,m,j].sum()-loss[zz==z,n,j].sum())>1e-14 for z in zones)})
    return rows,directions

def run_cohort(s,p,coords,parent_n,P,w,tag,old,prior,parent,ids):
    y=labels(s); e,xy,meta=edge_features(s,p,coords,parent_n,P,w,y,tag,prior,old)
    M,n,elig,A=memberships(s,p,coords,parent_n)
    i=e.i.to_numpy(int);j=e.j.to_numpy(int)
    D=(A[i]-A[j]).toarray()
    Ytip=np.column_stack([np.eye(K[rep])[y[rep]] for rep in REPS])
    Y=D@Ytip
    cap=e.species_tv.to_numpy()
    for rep,sl in SLICES.items():
        assert_ok(np.allclose(np.abs(Y[:,sl]).sum(axis=1)/2,e[rep],atol=1e-12),"Signed response replay")
    assert_ok(np.max(abs(D.sum(axis=1)))<1e-12,"Membership contrast not closed")
    C=kernels(s,P,w)
    xyblock=xy//5;b=pd.factorize(pd.MultiIndex.from_arrays([xyblock[:,0],xyblock[:,1]]),sort=True)[0]
    e=e.copy();e["bi"]=b[i];e["bj"]=b[j]
    zone=coords.zone.to_numpy(int)
    accepted=ids.reindex(s.key).to_numpy(str)
    assert_ok(len(set(accepted))==len(s) and all(v not in ("","nan","None","<NA>") for v in accepted),"Accepted identity gate")
    zcounts=np.column_stack([np.asarray(M[zone==z].sum(axis=0)).ravel() for z in range(6)])
    parent_by_cell=parent.groupby("cell")["id"].agg(lambda a:set(a))
    parent_by_sector={z:set(parent.loc[parent.zone==z,"id"]) for z in range(6)}
    results=[];direction=[];foldmeta=[];components=[]
    for design in ("edge_guard500","species_guard500"):
        preds=np.full((len(e),len(MODELS),Y.shape[1]),np.nan)
        for z,tr,te in folds(e,xy,GUARD):
            target=np.unique(np.r_[i[te],j[te]])
            if design=="edge_guard500":
                pr,scale=edge_fit(D,Y,tr,te,C,cap[te])
                row={"cohort":tag,"design":design,"zone":int(z),"test_pairs":len(te),"train_pairs":len(tr)}
            else:
                # Strict original accepted-ID target-sector guard plus all
                # parent native identities recorded within 5 grid cells of
                # target endpoints. No test labels or test differences in fit.
                pos=xy[target];rep=np.concatenate([pos,pos+[348,0],pos-[348,0]])
                near=cKDTree(rep).query(xy,p=np.inf)[0]<=GUARD
                banned=set(parent_by_sector[z])
                for cell in np.flatnonzero(near):
                    if cell in parent_by_cell.index:banned.update(parent_by_cell.loc[cell])
                train=guard_masks(zcounts[:,z]>0,accepted,banned)["parent_identity"]
                assert_ok(not np.isin(accepted[train],list(banned)).any(),"Accepted guard leak")
                assert_ok(A[target][:,train].nnz==0,"Training species present in target endpoints")
                pr,scale=label_fit(D,Ytip,train,te,C,cap[te])
                # Identity-only predictor has no information for new species.
                assert_ok(np.max(abs(pr[:,MODELS.index("species"),:]))<1e-10,"Species-only leaked")
                row={"cohort":tag,"design":design,"zone":int(z),"test_pairs":len(te),
                     "train_keys":int(train.sum()),"target_sector_keys":int((zcounts[:,z]>0).sum()),
                     "extra_buffer_exclusions":int(((zcounts[:,z]==0)&np.isin(accepted,list(banned))).sum())}
            preds[te]=pr;row["kernel_scales"]=scale;foldmeta.append(row)
        assert_ok(np.isfinite(preds).all(),"Missing predictions")
        loss=np.stack([((preds[:,:,sl]-Y[:,None,sl])**2).mean(axis=2) for sl in SLICES.values()],axis=2)
        for support,mask in (("all_pairs",np.ones(len(e),bool)),("common_anchors",e.anchor.to_numpy(bool))):
            a,b=summarize(e.loc[mask].reset_index(drop=True),loss[mask],preds[mask],Y[mask],tag,design,support)
            results.extend(a);direction.extend(b)
        # Four-class category-specific results on all edges; same fitting.
        for rep in ("photo4","external4"):
            sl=SLICES[rep];obs=Y[:,sl]
            for c,name in enumerate(PALETTE):
                true=obs[:,c];nz=np.abs(true)>1e-12
                for m,model in enumerate(MODELS):
                    v=preds[:,m,sl][:,c]
                    components.append({"cohort":tag,"design":design,"representation":rep,"colour":name,
                      "model":model,"mse":float(np.mean((true-v)**2)),
                      "sign_accuracy":float(np.mean((np.sign(v[nz])==np.sign(true[nz]))&(np.abs(v[nz])>1e-12))) if nz.any() else None,
                      "nonzero_pairs":int(nz.sum())})
    return meta,results,direction,foldmeta,components

def self_test():
    # Small species matrix, full vector responses, unseen species identity.
    rng=np.random.default_rng(23);N=20
    y=np.column_stack([np.eye(K[r])[rng.integers(K[r],size=N)] for r in REPS])
    D=np.zeros((12,N));D[np.arange(12),np.arange(12)]=1;D[np.arange(12),np.arange(12)+1]=-1
    g=np.repeat(np.arange(5),4);f=np.repeat(np.arange(2),10)
    G=(g[:,None]==g[None,:]).astype(float);F=(f[:,None]==f[None,:]).astype(float)
    C={"species":np.eye(N),"genus":G,"family":F,"branch":G+F+.1*np.eye(N)}
    tr=np.arange(8);te=np.arange(8,12);cap=np.ones(len(te))
    a,_=edge_fit(D,D@y,tr,te,C,cap)
    changed=(D@y).copy();changed[te]=rng.normal(size=changed[te].shape)
    b,_=edge_fit(D,changed,tr,te,C,cap)
    assert_ok(np.array_equal(a,b),"Target response leakage")
    rev,_=edge_fit(D,-D@y,tr,te,C,cap)
    assert_ok(np.allclose(rev,-a),"Antisymmetry failure")
    mask=np.arange(N)>13
    # Label fitter requires >10 training labels; use independent toy frame.
    N=30; y=np.column_stack([np.eye(K[r])[rng.integers(K[r],size=N)] for r in REPS])
    D=np.zeros((3,N));D[np.arange(3),np.arange(3)]=1;D[np.arange(3),np.arange(3)+1]=-1
    C={k:np.eye(N) for k in ("species","genus","family","branch")}
    tr=np.arange(N)>=10
    a,_=label_fit(D,y,tr,np.arange(3),C,np.ones(3))
    z=y.copy();z[~tr]=rng.normal(size=z[~tr].shape)
    b,_=label_fit(D,z,tr,np.arange(3),C,np.ones(3))
    assert_ok(np.array_equal(a,b) and np.max(abs(a))<1e-10,"Unseen identity or target-label leak")
    print("SIGNED_LINEAGE_SELF_TEST_PASS",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--source",type=Path);ap.add_argument("--out",type=Path);ap.add_argument("--self-test",action="store_true");a=ap.parse_args()
    self_test()
    if a.self_test:return
    old=json.loads(PRIOR.read_text())["result"];branch=json.loads(BRANCH.read_text())["result"]
    prev=json.loads(PREV.read_text())["result"]
    assert_ok(old["status"]=="COMPLETE_NESTED_COLOUR_RESOLUTION" and branch["status"]=="COMPLETE_CROSSREPO_PHYLO" and prev["status"]=="COMPLETE_PHYLOGENETIC_GEOGRAPHIC_TRANSFER","Prior status")
    old["branch_geographic"]=branch["geographic"]
    assert_ok(digest(a.source/"BHL.csv.gz")==BHL_SHA,"BHL digest")
    ev=pd.read_csv(a.source/"BHL.csv.gz",dtype=str,keep_default_na=False)
    assert_ok(len(ev)==27095 and ev.source_provider.eq("nhm_adept_bhl_2026").all(),"BHL source")
    ev=ev.loc[ev.trait_name.eq("flower_primary_color")];assert_ok(len(ev)==21712,"BHL rows")
    sp,p,coords,parent_n=source_data(a.source);tips,ed=read_tree(a.source)
    nm,_,_=get_wcvp_source(a.source/"WCVP")
    ids=match_gbif_to_wcvp(sp,nm).set_index("key").wcvp_accepted_plant_name_id
    ix=pd.MultiIndex.from_frame(coords[["grid_x","grid_y"]])
    par=p.copy();par["id"]=par.specieskey.map(ids);assert_ok(par.id.notna().all(),"Parent identity missing")
    par["cell"]=ix.get_indexer(pd.MultiIndex.from_frame(par[["grid_x","grid_y"]]))
    assert_ok((par.cell>=0).all(),"Parent cell missing")
    par["zone"]=coords.zone.to_numpy()[par.cell.to_numpy()]
    parent=par[["id","cell","zone"]].drop_duplicates()
    metas=[];pooled=[];direction=[];foldmeta=[];components=[]
    for tag,fields,expected in [("explicit_perianth",{"petal","corolla"},732),("generic_flower",{"petal","corolla","flower"},1149)]:
        ext,_=external_sets(ev,fields)
        s=sp.loc[~sp.species.duplicated(keep=False)].copy();s["photo"]=s.source_hue9.map(PHOTO);s=s.merge(ext,on="species",validate="one_to_one")
        s=s.loc[s.external_status.eq("single")&s.photo.notna()&s.key.isin(set(p.specieskey))]
        s=s.merge(tips[["tip","binomial","family"]],left_on="species",right_on="binomial",validate="one_to_one").sort_values("key").reset_index(drop=True)
        assert_ok(len(s)==expected,"Exact tip support")
        P,w,_=paths_for(s.tip.to_numpy(),ed)
        ref=next(x for x in old["cohorts"] if x["cohort"]==tag)
        m,r,d,f,c=run_cohort(s,p,coords,parent_n,P,w,tag,old,ref,parent,ids)
        p0=next(x for x in prev["cohorts"] if x["cohort"]==tag)
        assert_ok(m["pairs"]==p0["pairs"] and m["max_error"]<1e-11,"Previous edge frame drift")
        metas.append(m);pooled.extend(r);direction.extend(d);foldmeta.extend(f);components.extend(c)
        print("COHORT",json.dumps(m),flush=True)
    a.out.mkdir(parents=True,exist_ok=False)
    for name,rows in [("cohorts",metas),("pooled",pooled),("direction",direction),("folds",foldmeta),("components",components)]:
        pd.DataFrame(rows).to_csv(a.out/f"{name}.csv",index=False)
    report={"status":"COMPLETE_SIGNED_LINEAGE_TRANSFER","cohorts":metas,"pooled":pooled,"direction":direction,
        "folds":foldmeta,"components":components,"bootstrap_draws":B,"seed":SEED,"ridge":RIDGE,"guard_cells":GUARD,
        "no_outcome_tuning":True,"species_guard_identity_disjoint":True,
        "source_labels_changed":False,"files_sha256":{f.name:digest(f) for f in sorted(a.out.glob("*.csv"))}}
    (a.out/"receipt.json").write_text(json.dumps(report,indent=2,allow_nan=False,default=int)+"\n")
    print("MOIS_SIGNED_LINEAGE_RESULT",json.dumps({k:v for k,v in report.items() if k not in ("direction","components")},allow_nan=False,default=int),flush=True)
    print("MOIS_SIGNED_LINEAGE_DIRECTION",json.dumps(direction,allow_nan=False,default=int),flush=True)
    print("MOIS_SIGNED_LINEAGE_COMPONENTS",json.dumps(components,allow_nan=False,default=int),flush=True)
if __name__=="__main__":main()
