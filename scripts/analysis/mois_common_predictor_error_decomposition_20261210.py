#!/usr/bin/env python3
"""Same donor fit, same endpoints: absolute and signed error decomposition.
Primary: project each tip score to a four-class simplex before aggregation.
Sensitivity: raw affine scores (not probabilities). The prior clipped-edge
prediction is replayed but not used for the common-predictor comparison.
No new null permutations, model/scale tuning or validation source.
"""
import argparse,json,hashlib
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.linalg import cho_factor,cho_solve
from scipy.spatial import cKDTree
from scripts.analysis.mois_signed_lineage_transfer_20261209 import (
    memberships,edge_features,PRIOR,BRANCH,REPS,K,SLICES,RIDGE,GUARD,SEED,
    read_tree,paths_for,BHL_SHA,PALETTE,PHOTO,source_data,external_sets,digest,assert_ok,
    labels,kernels,get_wcvp_source,match_gbif_to_wcvp,guard_masks,constrain)
from scripts.analysis.mois_taxonomy_preserving_tree_null_20261209 import scale,predict,prepare_fold
from scripts.analysis.mois_baseflor_northern_replication_20261209 import reconstruct,edge_frame,QUAL

BHL=Path("results/source_receipts/mois_signed_lineage_transfer_20261209_log_receipt.json")
BASE=Path("results/source_receipts/mois_baseflor_northern_replication_20261209_log_receipt.json")
MODES=("simplex","affine")
MODELS=("global","genus","taxonomy_scaled","taxonomy_phylogeny")
SOURCES=("photo4","external4")
WEIGHTS=("pooled_edges","equal_sector")
COMPS=(("global","genus"),("global","taxonomy_phylogeny"),("taxonomy_scaled","taxonomy_phylogeny"))
BOOT=4999
def verify_archive(path,rec):
    assert_ok(digest(path)==(rec["provenance"].get("reported_digest") or rec["provenance"]["artifact_reported_digest"]).split(":")[-1],"Prior result ZIP hash")
    with ZipFile(path) as z:
        assert_ok(z.testzip() is None,"Prior archive CRC")
        for name,h in rec["files_sha256"].items():
            a=[v for v in z.namelist() if v.rsplit("/",1)[-1]==name]
            assert_ok(len(a)==1,"Archive member uniqueness")
            assert_ok(hashlib.sha256(z.read(a[0])).hexdigest()==h,"Prior CSV digest "+name)

def simplex(p):
    u=np.sort(p,axis=1)[:,::-1];css=np.cumsum(u,axis=1)-1.
    k=np.arange(1,p.shape[1]+1)
    j=(u-css/k>0).sum(axis=1)-1
    theta=css[np.arange(len(p)),j]/(j+1)
    q=np.maximum(p-theta[:,None],0.)
    assert_ok(np.allclose(q.sum(axis=1),1,atol=1e-12),"Simplex closure")
    return q

def scores(C,t,Y):
    """Exactly centered ridge fit, with the training-only intercept restored."""
    n=len(t);A=C[np.ix_(t,t)];a=A.mean(axis=0)
    H=A-a[:,None]-a[None,:]+a.mean()
    H=(H+H.T)/2;H.flat[::n+1]+=n*RIDGE
    mu=Y[t].mean(axis=0)
    alpha=cho_solve(cho_factor(H,lower=True,check_finite=False),Y[t]-mu,check_finite=False)
    alpha-=alpha.mean(axis=0)
    beta=C[:,t]@alpha
    return mu+beta-beta[t].mean(axis=0)

def components(x,y):
    """x,y: endpoint errors, last axis palette components.
    L = mean endpoint squared loss; Q = squared signed difference loss.
    Common offset mu is averaged across both endpoints. All norms are
    divided by four, so every loss is per colour component."""
    L=((x*x+y*y)/2).mean(axis=-1)
    Q=((x-y)**2).mean(axis=-1)
    cross=(x*y).mean(axis=-1);mid=(((x+y)/2)**2).mean(axis=-1)
    assert_ok(np.max(abs(Q-2*L+2*cross))<1e-11 and np.max(abs(L-mid-Q/4))<1e-11,"Error identity")
    return np.concatenate([L[...,None],Q[...,None],(x+y)/2],axis=-1)

def pack_metrics(mu):
    # mu is sector means of [L,Q, mean-error vector]. Do not pool
    # sector means before squaring the regional error offset.
    L=mu[...,0];Q=mu[...,1]
    bias=(mu[...,2:]**2).mean(axis=-1)
    cross=L-Q/2;mid=L-Q/4
    centered=L-bias
    assert_ok(np.min(centered)>-1e-10,"Negative centered loss")
    return np.stack([L,Q,bias,centered,cross,cross-bias,mid],axis=-1)

METRICS=("level_mse","signed_mse","sector_mean_bias_mse","centered_level_mse","cross_endpoint_error","centered_cross_endpoint_error","midpoint_mse")
MI={v:i for i,v in enumerate(METRICS)}

def aggregate(mom,e):
    z=e.zone.to_numpy();zs=sorted(set(z));n=np.array([(z==v).sum() for v in zs])
    sector=np.stack([pack_metrics(mom[z==v].mean(axis=0)) for v in zs])
    return {w:np.average(sector,axis=0,weights=n if w=="pooled_edges" else None) for w in WEIGHTS},sector,zs

def resample(mom,e):
    # Same block multipliers for all modes/models/sources and both tasks.
    b=e[["bi","bj"]].to_numpy(int);vals=np.unique(b)
    bi=np.searchsorted(vals,b[:,0]);bj=np.searchsorted(vals,b[:,1]);z=e.zone.to_numpy()
    keys=pd.MultiIndex.from_arrays([z,np.minimum(bi,bj),np.maximum(bi,bj)])
    ix,un=pd.factorize(keys,sort=True);shape=mom.shape[1:];flat=mom.reshape(len(e),-1)
    a=np.zeros((len(un),flat.shape[1]));np.add.at(a,ix,flat)
    cnt=np.bincount(ix,minlength=len(un));zz=np.asarray(un.get_level_values(0))
    u=np.asarray(un.get_level_values(1));v=np.asarray(un.get_level_values(2))
    rng=np.random.default_rng(SEED);out={w:np.empty((BOOT,)+shape[:-1]+(len(METRICS),)) for w in WEIGHTS}
    for k in range(0,BOOT,100):
        n=min(BOOT-k,100);w=rng.exponential(1.,size=(n,len(vals)))
        W=w[:,u]*np.where(u[None,:]==v[None,:],1.,w[:,v])
        parts=[];dens=[]
        for sector in sorted(set(z)):
            mask=zz==sector;den=W[:,mask]@cnt[mask]
            means=(W[:,mask]@a[mask])/den[:,None]
            parts.append(pack_metrics(means.reshape((n,)+shape)));dens.append(den)
        parts=np.stack(parts,axis=1);dens=np.stack(dens,axis=1)
        out["equal_sector"][k:k+n]=parts.mean(axis=1)
        out["pooled_edges"][k:k+n]=(parts*dens.reshape(dens.shape+(1,)*(parts.ndim-2))).sum(axis=1)/dens.sum(axis=1).reshape((n,)+(1,)*(parts.ndim-2))
    return out,len(vals)

def results(mom,e,tag,support):
    a,sec,zs=aggregate(mom,e);boot,nb=resample(mom,e)
    rows=[];contr=[];sector=[]
    def interval(x):return [float(v) for v in np.quantile(x,[.025,.975])]
    for w in WEIGHTS:
        for i,mode in enumerate(MODES):
            for j,model in enumerate(MODELS):
                for k,rep in enumerate(SOURCES):
                    v=a[w][i,j,k];d=boot[w][:,i,j,k]
                    # fraction of half-Q removed by same-direction errors,
                    # relative to the two endpoint level losses.
                    cancel=v[4]/v[0];frac=v[2]/v[0]
                    rows.append({"cohort":tag,"support":support,"weighting":w,"mode":mode,
                      "model":model,"representation":rep,"pairs":len(e),"blocks":nb,
                      **dict(zip(METRICS,map(float,v))),
                      "cancellation":float(cancel),"cancellation_range":interval(d[:,4]/d[:,0]),
                      "sector_bias_fraction":float(frac),"sector_bias_fraction_range":interval(d[:,2]/d[:,0])})
            for base,model in COMPS:
                j=MODELS.index(base);h=MODELS.index(model)
                for k,rep in enumerate(SOURCES):
                    v=a[w][i,j,k];u=a[w][i,h,k]
                    d=boot[w][:,i,j,k];f=boot[w][:,i,h,k]
                    gains=1-u[:2]/v[:2];sim=1-f[:,:2]/d[:,:2]
                    # Additional centered level skill, with sector mean
                    # offsets removed using evaluation errors only. Diagnostic,
                    # not an out-of-sample calibrated prediction.
                    cl=1-u[3]/v[3] if v[3]>1e-14 else None
                    contr.append({"cohort":tag,"support":support,"weighting":w,"mode":mode,
                      "base":base,"model":model,"representation":rep,
                      "level_gain":float(gains[0]),"level_gain_range":interval(sim[:,0]),
                      "signed_gain":float(gains[1]),"signed_gain_range":interval(sim[:,1]),
                      "signed_minus_level_gain":float(gains[1]-gains[0]),
                      "signed_minus_level_range":interval(sim[:,1]-sim[:,0]),
                      "centered_level_gain":None if cl is None else float(cl),
                      "level_mse_change":float(v[0]-u[0]),"bias_mse_change":float(v[2]-u[2]),
                      "centered_level_mse_change":float(v[3]-u[3]),
                      "midpoint_mse_change":float(v[6]-u[6]),"quarter_signed_mse_change":float((v[1]-u[1])/4),
                      "cross_error_change":float(v[4]-u[4]),"centered_cross_error_change":float(v[5]-u[5])})
    for h,z in enumerate(zs):
        for i,mode in enumerate(MODES):
            for j,model in enumerate(MODELS):
                for k,rep in enumerate(SOURCES):
                    v=sec[h,i,j,k]
                    sector.append({"cohort":tag,"support":support,"zone":int(z),"mode":mode,"model":model,
                      "representation":rep,"pairs":int((e.zone==z).sum()),**dict(zip(METRICS,map(float,v)))})
    return rows,contr,sector

def make_parent(sp,p,coords,src):
    nm,_,_=get_wcvp_source(src/"WCVP")
    ids=match_gbif_to_wcvp(sp,nm).set_index("key").wcvp_accepted_plant_name_id
    par=p.copy();par["id"]=par.specieskey.map(ids)
    assert_ok(par.id.notna().all(),"Parent ID")
    ix=pd.MultiIndex.from_frame(coords[["grid_x","grid_y"]])
    par["cell"]=ix.get_indexer(pd.MultiIndex.from_frame(par[["grid_x","grid_y"]]))
    assert_ok((par.cell>=0).all(),"Parent cell")
    par["zone"]=coords.zone.to_numpy()[par.cell.to_numpy()]
    return par[["id","cell","zone"]].drop_duplicates(),ids

def fit_cohort(s,p,coords,parent_n,parent,ids,ed,tag,e,meta,oldfolds,prior):
    P,w,_=paths_for(s.tip.to_numpy(),ed);C=kernels(s,P,w)
    M,n,elig,A=memberships(s,p,coords,parent_n);N=len(s)
    zone=coords.zone.to_numpy(int);xy=coords[["grid_x","grid_y"]].to_numpy(int)
    i=e.i.to_numpy(int);j=e.j.to_numpy(int);D=(A[i]-A[j]).toarray();cap=abs(D).sum(axis=1)/2
    block=pd.factorize(pd.MultiIndex.from_arrays([xy[:,0]//5,xy[:,1]//5]),sort=True)[0]
    e=e.copy();e["bi"]=block[i];e["bj"]=block[j]
    y=labels(s);Ytip=np.column_stack([np.eye(K[r])[y[r]] for r in REPS]);Y=D@Ytip
    a=ids.reindex(s.key).to_numpy(str);assert_ok(len(set(a))==N and all(x not in ("","nan","None","<NA>") for x in a),"Accepted IDs")
    zcount=np.column_stack([np.asarray(M[zone==z].sum(axis=0)).ravel() for z in range(6)])
    bycell=parent.groupby("cell")["id"].agg(set);byzone={z:set(parent.loc[parent.zone==z,"id"]) for z in range(6)}
    # E x mode x model x source x moments
    mom=np.full((len(e),2,4,2,6),np.nan)
    oldloss=np.full((len(e),2,2),np.nan)
    cell_replay=[];cal=[];foldmeta=[]
    for z in sorted(set(e.zone)):
        te=np.flatnonzero(e.zone.to_numpy()==z);target=np.unique(np.r_[i[te],j[te]])
        pos=xy[target];rep=np.concatenate([pos,pos+[348,0],pos-[348,0]])
        near=cKDTree(rep).query(xy,p=np.inf)[0]<=GUARD
        banned=set(byzone[z])
        for c in np.flatnonzero(near):
            if c in bycell.index:banned.update(bycell.loc[c])
        train=guard_masks(zcount[:,z]>0,a,banned)["parent_identity"];t=np.flatnonzero(train)
        old=next(x for x in oldfolds if x["zone"]==z)
        assert_ok(len(t)==old["train_keys"] and len(te)==old["test_pairs"],"Prior strict fold support")
        cells=elig[zone[elig]==z]
        assert_ok(A[cells][:,train].nnz==0 and not set(a[train])&banned,"Target leakage")
        tax=sum(C[k]/scale(C[k],t) for k in ("species","genus","family"))
        matrices=[tax*(4/3),tax+C["branch"]/scale(C["branch"],t)]
        # Same raw kernel scores for both absolute and signed tasks.
        raw=[scores(x,t,Ytip) for x in matrices]
        fd=prepare_fold(t,Ytip,D,te,cap,tax)
        for h,(mat,S) in enumerate(zip(matrices,raw)):
            q=constrain(D[te]@S,cap[te])
            assert_ok(np.max(abs(q-predict(mat,fd)))<1e-9,"Old clipped signed replay")
            oldloss[te,h]=np.column_stack([((q[:,SLICES[r]]-Y[te,SLICES[r]])**2).mean(axis=1) for r in SOURCES])
        g=s.genus.to_numpy(str);foldmeta.append({"cohort":tag,"zone":int(z),"train_keys":len(t),"pairs":len(te),"endpoint_cells":len(target),"all_cells":len(cells)})
        for k,rep in enumerate(SOURCES):
            sl=SLICES[rep];yt=Ytip[:,sl];pi=(yt[t].sum(axis=0)+.5)/(len(t)+2)
            global_p=np.tile(pi,(N,1));gp=global_p.copy()
            for gg in np.unique(g[t]):
                tt=t[g[t]==gg];gp[g==gg]=(yt[tt].sum(axis=0)+5*pi)/(len(tt)+5)
            rawp=[global_p,gp]+[q[:,sl] for q in raw]
            obs=A[cells]@yt
            if tag=="baseflor_north":
                ref=next(x for x in prior["genus_cells"] if x["zone"]==z and x["representation"]==rep)
                for name,pred in (("global_mse",global_p),("genus_mse",gp)):
                    err=abs(float(((obs-A[cells]@pred)**2).mean())-ref[name]);assert_ok(err<1e-10,"Baseflor cell replay")
                    cell_replay.append(err)
            for h,model in enumerate(MODELS):
                P0=rawp[h]
                assert_ok(np.max(abs(P0.sum(axis=1)-1))<1e-9,"Affine closure")
                test_tips=np.flatnonzero(np.asarray(M[target].sum(axis=0)).ravel()>0)
                violations=(P0[test_tips]<-1e-12).any(axis=1)|(P0[test_tips]>1+1e-12).any(axis=1)
                cal.append({"cohort":tag,"zone":int(z),"representation":rep,"model":model,
                  "target_tips":len(test_tips),"affine_invalid_tips":int(violations.sum()),
                  "min_score":float(P0[test_tips].min()),"max_score":float(P0[test_tips].max())})
                for u,mode in enumerate(MODES):
                    P1=simplex(P0) if mode=="simplex" else P0
                    # No edge-specific clipping: each edge is exactly the
                    # difference of its two predictions. One fit, one P1.
                    er=A[target]@(P1-yt)
                    posidx=pd.Index(target)
                    x=er[posidx.get_indexer(i[te])];v=er[posidx.get_indexer(j[te])]
                    assert_ok(np.max(abs((x-v)-D[te]@(P1-yt)))<1e-10,"Same predictor contrast")
                    mom[te,u,h,k]=components(x,v)
    assert_ok(np.isfinite(mom).all() and np.isfinite(oldloss).all(),"Prediction incomplete")
    replay=[]
    for h,model in enumerate(MODELS[2:]):
        for k,rep in enumerate(SOURCES):
            if tag=="baseflor_north":
                row=next(x for x in prior["pooled"] if x["weighting"]=="pooled_edges" and x["representation"]==rep and x["base"]=="taxonomy_scaled" and x["model"]=="taxonomy_phylogeny")
                ref=row["base_mse" if h==0 else "model_mse"]
            else:
                row=next(x for x in prior["direction"] if x["cohort"]==tag and x["design"]=="species_guard500" and x["support"]=="all_pairs" and x["representation"]==rep and x["model"]==model)
                ref=row["mse"]
            err=abs(float(oldloss[:,h,k].mean())-ref);assert_ok(err<1e-10,"Prior signed loss replay")
            replay.append(err)
    rr,cc,ss=results(mom,e,tag,"all_pairs")
    # Common origins: descriptive only, no new ranges or tests; same
    # endpoint error moments, no retraining.
    common=e.anchor.to_numpy(bool);sens=[]
    if common.any():
        aa,_,zs=aggregate(mom[common],e.loc[common])
        for w,v in aa.items():
            for u,mode in enumerate(MODES):
                for k,rep in enumerate(SOURCES):
                    b=v[u,2,k];d=v[u,3,k];sens.append({"cohort":tag,"weighting":w,"mode":mode,"representation":rep,"pairs":int(common.sum()),"sectors":len(zs),
                      "level_gain":float(1-d[0]/b[0]),"signed_gain":float(1-d[1]/b[1]),"cancellation":float(d[4]/d[0])})
    meta.update({"prior_signed_replays":len(replay),"max_replay_error":max(replay),"prior_cell_replays":len(cell_replay),"max_cell_replay_error":max(cell_replay,default=0.)})
    return meta,rr,cc,ss,cal,foldmeta,sens

def self_test():
    a=np.array([[.2,-.2,0.,0.],[.1,-.1,0.,0.]])
    b=a.copy();q=components(a,b);v=pack_metrics(q.mean(axis=0))
    assert_ok(v[1]==0 and abs(v[4]-v[0])<1e-12,"Common bias cancellation")
    c=components(a,-a);u=pack_metrics(c.mean(axis=0))
    assert_ok(abs(u[1]-4*u[0])<1e-12 and abs(u[4]+u[0])<1e-12,"Opposing error test")
    pp=np.array([[-.1,.2,.4,.5],[.2,.3,.3,.2]])
    z=simplex(pp);assert_ok(np.all(z>=0) and np.allclose(z[1],pp[1]),"Simplex projection")
    e=pd.DataFrame({"zone":[0,0,2,4],"bi":[1,1,3,5],"bj":[2,2,3,6]})
    mom=np.tile(np.array([.1,.05,0.,0.,0.,0.]),(4,2,4,2,1))
    sim,_=resample(mom,e);assert_ok(all(np.allclose(x[...,0],.1) for x in sim.values()),"Constant loss bootstrap")
    rng=np.random.default_rng(17);n=12;A=rng.normal(size=(n,5));C=A@A.T+np.eye(n);Y=np.eye(4)[rng.integers(4,size=n)];t=np.arange(6)
    x=scores(C,t,Y);Y2=Y.copy();Y2[6:]=Y2[6:][:,::-1]
    assert_ok(np.array_equal(x,scores(C,t,Y2)) and np.allclose(x.sum(axis=1),1),"Score target leakage or closure")
    print("COMMON_PREDICTOR_SELF_TEST_PASS",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--source",type=Path);ap.add_argument("--out",type=Path);ap.add_argument("--self-test",action="store_true");a=ap.parse_args()
    self_test()
    if a.self_test:return
    bhl=json.loads(BHL.read_text());base=json.loads(BASE.read_text())
    assert_ok(bhl["status"]=="COMPLETE_SIGNED_LINEAGE_TRANSFER" and base["status"]=="COMPLETE_BASEFLOR_NORTHERN_REPLICATION","Prior results")
    verify_archive(a.source/"prior_signed.zip",bhl);verify_archive(a.source/"prior_baseflor.zip",base)
    old=json.loads(PRIOR.read_text())["result"];old["branch_geographic"]=json.loads(BRANCH.read_text())["result"]["geographic"]
    assert_ok(digest(a.source/"BHL.csv.gz")==BHL_SHA,"BHL digest")
    ev=pd.read_csv(a.source/"BHL.csv.gz",dtype=str,keep_default_na=False)
    assert_ok(len(ev)==27095 and ev.source_provider.eq("nhm_adept_bhl_2026").all(),"BHL frame")
    ev=ev.loc[ev.trait_name.eq("flower_primary_color")];assert_ok(len(ev)==21712,"BHL rows")
    sp,p,coords,parent_n=source_data(a.source);tips,ed=read_tree(a.source);parent,ids=make_parent(sp,p,coords,a.source)
    allrows=[[] for _ in range(7)]
    for tag,fields,expected in [("explicit_perianth",{"petal","corolla"},732),("generic_flower",{"petal","corolla","flower"},1149)]:
        ext,_=external_sets(ev,fields)
        s=sp.loc[~sp.species.duplicated(keep=False)].copy();s["photo"]=s.source_hue9.map(PHOTO);s=s.merge(ext,on="species",validate="one_to_one")
        s=s.loc[s.external_status.eq("single")&s.photo.notna()&s.key.isin(set(p.specieskey))]
        s=s.merge(tips[["tip","binomial","family"]],left_on="species",right_on="binomial",validate="one_to_one").sort_values("key").reset_index(drop=True)
        assert_ok(len(s)==expected,"Exact-tip support")
        P,w,_=paths_for(s.tip.to_numpy(),ed)
        ref=next(x for x in old["cohorts"] if x["cohort"]==tag)
        e,xy,meta=edge_features(s,p,coords,parent_n,P,w,labels(s),tag,ref,old)
        orig=next(x for x in bhl["cohorts"] if x["cohort"]==tag)
        assert_ok(meta==orig,"Prior cohort metadata replay")
        f=[x for x in bhl["folds"] if x["cohort"]==tag and x["design"]=="species_guard500"]
        result=fit_cohort(s,p,coords,parent_n,parent,ids,ed,tag,e,meta,f,bhl)
        allrows[0].append(result[0])
        for k in range(1,7):allrows[k].extend(result[k])
        print("COMMON_PREDICTOR_COHORT",tag,json.dumps(result[0]),flush=True)
    s,p,coords,parent_n,parent,ids,ed,sup,_=reconstruct(a.source,json.loads(QUAL.read_text()))
    M,A,elig,e,D,cap,zone,xy=edge_frame(s,p,coords,parent_n)
    tag="baseflor_north"
    meta={"cohort":tag,"keys":len(s),"incidences":M.nnz,"cells":len(elig),"pairs":len(e),"anchors":int(e.anchor.sum()/5)}
    result=fit_cohort(s,p,coords,parent_n,parent,ids,ed,tag,e,meta,base["folds"],base)
    allrows[0].append(result[0])
    for k in range(1,7):allrows[k].extend(result[k])
    names=("cohorts","metrics","contrasts","sector","score_validity","folds","anchors")
    a.out.mkdir(parents=True,exist_ok=False)
    for name,rows in zip(names,allrows):pd.DataFrame(rows).to_csv(a.out/f"{name}.csv",index=False)
    report={"status":"COMPLETE_COMMON_PREDICTOR_DECOMPOSITION","cohorts":allrows[0],
        "metrics":allrows[1],"contrasts":allrows[2],"sector":allrows[3],"score_validity":allrows[4],
        "folds":allrows[5],"anchors":allrows[6],"primary_mode":"simplex","sensitivity_mode":"affine",
        "same_fitted_tip_scores_for_level_and_signed":True,"no_edge_clipping_in_new_analysis":True,
        "old_clipped_losses_replayed":True,"prior_signed_and_baseflor_archives_byte_verified":True,
        "global_six_sector_baseflor_gate":"HOLD_UNCHANGED","bootstrap_draws":BOOT,"seed":SEED,
        "files_sha256":{f.name:digest(f) for f in sorted(a.out.glob("*.csv"))}}
    (a.out/"receipt.json").write_text(json.dumps(report,indent=2,allow_nan=False,default=int)+"\n")
    # Full-precision logs for the main aggregates; sector and score rows
    # separately to keep each log record bounded.
    print("MOIS_COMMON_PREDICTOR_RESULT",json.dumps({k:v for k,v in report.items() if k not in names[1:]},allow_nan=False,default=int),flush=True)
    for name,rows in zip(names[1:],allrows[1:]):
        for tag in ("explicit_perianth","generic_flower","baseflor_north"):
            print("MOIS_COMMON_"+name.upper(),tag,json.dumps([x for x in rows if x["cohort"]==tag],allow_nan=False,default=int),flush=True)
if __name__=="__main__":main()
