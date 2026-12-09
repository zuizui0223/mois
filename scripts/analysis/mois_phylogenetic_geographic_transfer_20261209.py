#!/usr/bin/env python3
"""Held-out edge prediction on fixed MOIS x CHUN x turnover supports.

Predict magnitude (colour TV), not signed colour composition or unknown species
labels. Training uses observed contrast outcomes in other sectors. Target
species memberships and tree are known; species can recur across train/test.
Same edges and responses across all models. No tuning on outer losses.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from scripts.analysis.mois_crossrepo_phylogenetic_memory_20261209 import (
 read_tree,paths_for,BHL_SHA,PALETTE,PHOTO,source_data,external_sets,digest,assert_ok)
from scripts.analysis.mois_nested_colour_resolution_20261209 import labels,REPS
PRIOR=Path("results/source_receipts/mois_nested_colour_resolution_20261209_log_receipt.json")
BRANCH=Path("results/source_receipts/mois_crossrepo_phylogenetic_memory_20261209_log_receipt.json")
SEED=20261209
B=4999
RIDGE=.01
GUARD=5
MODELS=("geometry","taxonomy","phylogeny","taxonomy_phylogeny")
K={"photo2":2,"photo4":4,"photo8":8,"external2":2,"external4":4}
LAGS=(1,2,5,10,20)

def memberships(s,p,coords,parent_n):
    q=p.loc[p.specieskey.isin(s.key)]
    ix=pd.MultiIndex.from_frame(coords[["grid_x","grid_y"]])
    ii=ix.get_indexer(pd.MultiIndex.from_frame(q[["grid_x","grid_y"]]))
    jj=pd.Index(s.key).get_indexer(q.specieskey)
    assert_ok((ii>=0).all() and (jj>=0).all(),"Missing membership")
    M=sparse.csr_matrix((np.ones(len(q)),(ii,jj)),shape=(len(coords),len(s)))
    assert_ok(M.nnz==len(q),"Duplicated incidence")
    n=np.asarray(M.sum(axis=1)).ravel()
    eligible=np.flatnonzero((n>=20)&(parent_n.reindex(ix,fill_value=0).to_numpy()>=100))
    A=(sparse.diags(1/np.maximum(n,1))@M).tocsr()
    return M,n,eligible,A

def group_matrix(keys):
    c=pd.factorize(keys,sort=True)[0]
    return sparse.csr_matrix((np.ones(len(c)),(np.arange(len(c)),c)),shape=(len(c),int(c.max())+1))

def edge_features(s,p,coords,parent_n,P,w,y,tag,prior,old):
    M,n,elig,A=memberships(s,p,coords,parent_n)
    assert_ok(len(s)==prior["tree_keys"] and M.nnz==prior["tree_incidences"] and len(elig)==prior["eligible_cells"],"Prior support drift")
    xy=coords[["grid_x","grid_y"]].to_numpy(int);zone=coords.zone.to_numpy(int)
    loc={tuple(xy[i]):int(i) for i in elig}
    edges=[];anchors=[]
    for i in elig:
        for axis in (0,1):
            js=[loc.get((xy[i,0]+(l if axis==0 else 0),xy[i,1]+(l if axis==1 else 0))) for l in LAGS]
            js=[j if j is not None and zone[j]==zone[i] else None for j in js]
            common=all(j is not None for j in js)
            if common:anchors.append((i,axis))
            for l,j in zip(LAGS,js):
                if j is not None:edges.append((int(i),int(j),l,axis,common))
    assert_ok(len(anchors)==prior["anchors"],"Anchor replay")
    e=pd.DataFrame(edges,columns=["i","j","lag","axis","anchor"])
    i=e.i.to_numpy(int);j=e.j.to_numpy(int);e["zone"]=zone[i]
    assert_ok((zone[i]==zone[j]).all(),"Sector boundary")
    D=(A[i]-A[j]).tocsr()
    e["species_tv"]=np.asarray(abs(D).sum(axis=1)).ravel()/2
    e["T"]=np.asarray(D.power(2).sum(axis=1)).ravel()
    e["mean_log_richness"]=(np.log(n[i])+np.log(n[j]))/2
    e["richness_imbalance"]=np.abs(np.log(n[i]/n[j]))
    for name,k in (("genus_tv",s.genus.to_numpy(str)),("family_tv",s.family.to_numpy(str))):
        e[name]=np.asarray(abs(D@group_matrix(k)).sum(axis=1)).ravel()/2
    U=A@P.T
    den=np.asarray((U[i]+U[j])@w).ravel();num=np.asarray(abs(U[i]-U[j])@w).ravel()
    assert_ok((den>0).all(),"Branch denominator")
    e["branch_tv"]=num/den
    for name in REPS:
        Y=np.eye(K[name])[y[name]];e[name]=np.abs(D@Y).sum(axis=1)/2
        assert_ok((e[name]<=e.species_tv+1e-12).all(),"Colour TV contraction")
    assert_ok((e.genus_tv<=e.species_tv+1e-12).all() and (e.family_tv<=e.species_tv+1e-12).all(),"Taxon contraction")
    errors=[]
    for l in LAGS:
        q=e.loc[e.lag==l]
        for name in REPS:
            r=next(x for x in old["geographic"] if x["cohort"]==tag and x["support"]=="all_pairs" and x["lag_km"]==l*100 and x["comparison"]==name)
            assert_ok(len(q)==r["pairs"],"Edge support replay")
            errors.extend([abs(q[name].mean()-r["colour_tv"]),abs(q.species_tv.mean()-r["species_tv"])])
        for name in ("photo","external"):
            rr=next(x for x in old["branch_geographic"] if x["cohort"]==tag and x["lag_km"]==l*100 and x["label_source"]==name)
            errors.append(abs(q.branch_tv.mean()-rr["branch_weighted_TV"]))
    assert_ok(max(errors)<1e-11,"Frozen means drift")
    return e,xy,{"cohort":tag,"keys":len(s),"incidences":M.nnz,"cells":len(elig),"pairs":len(e),"anchors":len(anchors),"replayed":len(errors),"max_error":max(errors)}

def feature_matrix(e):
    # Exact geometry T and TV carry distinct richness and shared-key information.
    # Zero T possible for identical memberships; no undefined log transformation.
    st=e.species_tv.to_numpy();lag=np.log(e.lag.to_numpy(float))
    t=np.log1p(100*e.T.to_numpy())
    base=np.column_stack([st,st**2,t,t**2,lag,lag**2,st*lag,
                    e.mean_log_richness,e.richness_imbalance,e.axis])
    def expansion(v):
        v=np.asarray(v);return np.column_stack([v,v**2,v*st,v*lag])
    tx=np.column_stack([expansion(e.genus_tv),expansion(e.family_tv)])
    ph=expansion(e.branch_tv)
    return dict(zip(MODELS,(base,np.column_stack([base,tx]),
        np.column_stack([base,ph]),np.column_stack([base,tx,ph]))))

def ridge_predict(X,Y,tr,te,cap):
    # Same fixed penalty per standardized slope, intercept unpenalized.
    x=X[tr];mu=x.mean(axis=0);sd=x.std(axis=0);sd[sd<1e-12]=1.
    z=(x-mu)/sd;zt=(X[te]-mu)/sd
    ym=Y[tr].mean(axis=0)
    coef=np.linalg.solve(z.T@z/len(z)+RIDGE*np.eye(z.shape[1]),z.T@(Y[tr]-ym)/len(z))
    pred=ym+zt@coef
    # Algebraically valid interval for TV, same rule for every model.
    return np.clip(pred,0,cap[:,None])

def folds(e,xy,guard):
    zone=e.zone.to_numpy();i=e.i.to_numpy(int);j=e.j.to_numpy(int)
    for z in sorted(set(zone)):
        te=np.flatnonzero(zone==z);tr=np.flatnonzero(zone!=z)
        target=np.unique(np.r_[i[te],j[te]])
        if guard:
            # Periodic longitude in EPSG:6933 grid. A Chebyshev guard
            # excludes an entire edge if either endpoint lies in square.
            pos=xy[target];repeat=np.concatenate([pos,pos+[348,0],pos- [348,0]],axis=0)
            tree=cKDTree(repeat);dist=tree.query(xy,p=np.inf)[0]
            tr=tr[(dist[i[tr]]>guard)&(dist[j[tr]]>guard)]
            assert_ok(np.all(dist[np.r_[i[tr],j[tr]]]>guard),"Guard leakage")
        assert_ok(len(tr)>100 and not set(target)&set(np.r_[i[tr],j[tr]]),"Fold support/leakage")
        yield z,tr,te

def intervals(e,loss,tag,design,support):
    # Same fixed predictions for all comparisons and bootstrap. Crossed
    # endpoint block multipliers retain shared endpoint dependence more
    # directly than treating pair rows as independent. Within each draw,
    # each unique block receives one Exp(1) weight; same-block pairs use it once.
    # Conditional sensitivity, not an independent region/refit confidence interval.
    # Also origin-block resample for a second uncertainty reference.
    cols=[("geometry","phylogeny"),("geometry","taxonomy"),("taxonomy","taxonomy_phylogeny"),("phylogeny","taxonomy_phylogeny")]
    rows=[]; rng=np.random.default_rng(SEED)
    x=e[["bi","bj"]].to_numpy(int)
    block_values=np.unique(x);bi=np.searchsorted(block_values,x[:,0]);bj=np.searchsorted(block_values,x[:,1]);nb=len(block_values)
    # aggregate loss by unordered block pair, then bootstrap weights in chunks
    lo=np.minimum(bi,bj);hi=np.maximum(bi,bj)
    c,keys=pd.factorize(pd.MultiIndex.from_arrays([lo,hi]),sort=True)
    a=np.zeros((len(keys),len(MODELS),len(REPS)))
    np.add.at(a,c,loss)
    u=np.asarray(keys.get_level_values(0));v=np.asarray(keys.get_level_values(1))
    sums=np.zeros((B,len(MODELS),len(REPS)))
    for k in range(0,B,100):
        q=min(B-k,100);weights=rng.exponential(1.,size=(q,nb))
        W=weights[:,u]*np.where(u[None,:]==v[None,:],1.,weights[:,v])
        sums[k:k+q]=np.einsum("bi,ims->bms",W,a,optimize=True)
    totals=loss.sum(axis=0)
    for base,model in cols:
        i=MODELS.index(base);j=MODELS.index(model)
        for s,rep in enumerate(REPS):
            gain=1-totals[j,s]/totals[i,s]
            draw=1-sums[:,j,s]/sums[:,i,s]
            # Sector signs, with both endpoints in the same target sector.
            zs=np.unique(e.zone);ss=[]
            for z in zs:
                q=e.zone.to_numpy()==z
                ss.append(float(loss[q,i,s].sum()-loss[q,j,s].sum()))
            rows.append({"cohort":tag,"design":design,"support":support,"representation":rep,
                         "base":base,"model":model,"pairs":len(e),"blocks":nb,
                         "base_mse":float(totals[i,s]/len(e)),"model_mse":float(totals[j,s]/len(e)),
                         "gain":float(gain),"fixed_loss_lo":float(np.quantile(draw,.025)),
                         "fixed_loss_hi":float(np.quantile(draw,.975)),
                         "sectors_improved":int(sum(v>0 for v in ss)),"sectors":len(zs)})
    return rows

def evaluate(e,xy,tag):
    X=feature_matrix(e);Y=e[list(REPS)].to_numpy(float)
    # Pair uncertainty clusters (500km endpoints, no repeated sector code needed).
    xyblock=xy//5
    b=pd.factorize(pd.MultiIndex.from_arrays([xyblock[:,0],xyblock[:,1]]),sort=True)[0]
    e=e.copy();e["bi"]=b[e.i.to_numpy(int)];e["bj"]=b[e.j.to_numpy(int)]
    all_results=[];sector=[];lagrows=[];foldmeta=[]
    for design,guard in (("sector",0),("guard500",GUARD)):
        preds=np.full((len(e),len(MODELS),len(REPS)),np.nan)
        for z,tr,te in folds(e,xy,guard):
            foldmeta.append({"cohort":tag,"design":design,"zone":int(z),"train_edges":len(tr),"test_edges":len(te),
                             "train_endpoint_cells":len(np.unique(np.r_[e.i.iloc[tr],e.j.iloc[tr]])),
                             "test_endpoint_cells":len(np.unique(np.r_[e.i.iloc[te],e.j.iloc[te]]))})
            for k,model in enumerate(MODELS):
                preds[te,k,:]=ridge_predict(X[model],Y,tr,te,e.species_tv.to_numpy()[te])
        assert_ok(np.isfinite(preds).all(),"Unpredicted pairs")
        loss=(Y[:,None,:]-preds)**2
        for support,mask in (("all_pairs",np.ones(len(e),bool)),("common_anchors",e.anchor.to_numpy(bool))):
            if mask.sum()<100:continue
            all_results.extend(intervals(e.loc[mask].reset_index(drop=True),loss[mask],tag,design,support))
            for z in sorted(set(e.zone[mask])):
                zz=mask&(e.zone.to_numpy()==z)
                for s,rep in enumerate(REPS):
                    for m,model in enumerate(MODELS):
                        sector.append({"cohort":tag,"design":design,"support":support,"zone":int(z),"representation":rep,"model":model,"pairs":int(zz.sum()),"mse":float(loss[zz,m,s].mean())})
            for l in LAGS:
                zz=mask&(e.lag.to_numpy()==l)
                for s,rep in enumerate(REPS):
                    for m,model in enumerate(MODELS):
                        lagrows.append({"cohort":tag,"design":design,"support":support,"lag_km":l*100,"representation":rep,"model":model,"pairs":int(zz.sum()),"mse":float(loss[zz,m,s].mean())})
    return all_results,sector,lagrows,foldmeta

def self_test():
    e=pd.DataFrame({"species_tv":[.4,.6,.8,.2,.5],"T":[.01,.02,.03,.04,.02],"lag":[1,2,5,10,20],"axis":[0,1,0,1,0],
        "mean_log_richness":[4,4,4,4,4],"richness_imbalance":[0,.1,.2,0,.1],"genus_tv":[.3,.4,.5,.1,.2],"family_tv":[.1,.2,.3,.1,.1],"branch_tv":[.2,.3,.4,.1,.2]})
    X=feature_matrix(e);Y=np.ones((5,2))*.1
    pr=ridge_predict(X["taxonomy_phylogeny"],Y,np.array([0,1,2,3]),np.array([4]),np.array([.5]))
    assert_ok(np.allclose(pr,.1),"Constant-response fit test")
    yy=Y.copy();yy[-1]=.9
    assert_ok(np.array_equal(pr,ridge_predict(X["taxonomy_phylogeny"],yy,np.array([0,1,2,3]),np.array([4]),np.array([.5]))),"Target outcome leakage")
    print("EDGE_TRANSFER_SELF_TEST_PASS",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--source",type=Path);ap.add_argument("--out",type=Path);ap.add_argument("--self-test",action="store_true");a=ap.parse_args()
    self_test()
    if a.self_test:return
    old=json.loads(PRIOR.read_text())["result"];branch=json.loads(BRANCH.read_text())["result"]
    assert_ok(old["status"]=="COMPLETE_NESTED_COLOUR_RESOLUTION" and branch["status"]=="COMPLETE_CROSSREPO_PHYLO","Prior results")
    old["branch_geographic"]=branch["geographic"]
    assert_ok(digest(a.source/"BHL.csv.gz")==BHL_SHA,"BHL digest")
    ev=pd.read_csv(a.source/"BHL.csv.gz",dtype=str,keep_default_na=False)
    assert_ok(len(ev)==27095 and ev.source_provider.eq("nhm_adept_bhl_2026").all(),"BHL source")
    ev=ev.loc[ev.trait_name.eq("flower_primary_color")];assert_ok(len(ev)==21712,"BHL rows")
    sp,p,coords,parent_n=source_data(a.source);tips,ed=read_tree(a.source)
    meta=[];pooled=[];sectors=[];lags=[];foldmeta=[]
    for tag,fields,expected in [("explicit_perianth",{"petal","corolla"},732),("generic_flower",{"petal","corolla","flower"},1149)]:
        ext,_=external_sets(ev,fields)
        s=sp.loc[~sp.species.duplicated(keep=False)].copy();s["photo"]=s.source_hue9.map(PHOTO);s=s.merge(ext,on="species",validate="one_to_one")
        s=s.loc[s.external_status.eq("single")&s.photo.notna()&s.key.isin(set(p.specieskey))]
        s=s.merge(tips[["tip","binomial","family"]],left_on="species",right_on="binomial",validate="one_to_one").sort_values("key").reset_index(drop=True)
        assert_ok(len(s)==expected,"Exact tip support")
        P,w,_=paths_for(s.tip.to_numpy(),ed)
        ref=next(x for x in old["cohorts"] if x["cohort"]==tag)
        e,xy,m=edge_features(s,p,coords,parent_n,P,w,labels(s),tag,ref,old)
        r,sec,lag,fold=evaluate(e,xy,tag)
        meta.append(m);pooled.extend(r);sectors.extend(sec);lags.extend(lag);foldmeta.extend(fold)
        print("COHORT",json.dumps(m),flush=True)
    a.out.mkdir(parents=True,exist_ok=False)
    for name,rows in [("cohorts",meta),("pooled",pooled),("sectors",sectors),("lags",lags),("folds",foldmeta)]:
        pd.DataFrame(rows).to_csv(a.out/f"{name}.csv",index=False)
    result={"status":"COMPLETE_PHYLOGENETIC_GEOGRAPHIC_TRANSFER","cohorts":meta,"pooled":pooled,"folds":foldmeta,
            "bootstrap_draws":B,"seed":SEED,"ridge":RIDGE,"guard_cells":GUARD,
            "target_species_disjoint":False,"no_target_edge_outcomes_in_fit":True,
            "fixed_loss_endpoint_multiplier":True,"same_target_edges":True,
            "files_sha256":{f.name:digest(f) for f in sorted(a.out.glob("*.csv"))}}
    (a.out/"receipt.json").write_text(json.dumps(result,indent=2,allow_nan=False,default=int)+"\n")
    print("MOIS_PHYLO_GEO_TRANSFER_RESULT",json.dumps(result,allow_nan=False,default=int),flush=True)
if __name__=="__main__":main()
