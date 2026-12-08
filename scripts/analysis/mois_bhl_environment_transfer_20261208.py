#!/usr/bin/env python3
"""Matched independent-label environmental prediction, fixed design 2026-12-08.

Same BHL cohorts, full native footprints, target cells and parent accepted-ID
sector exclusions as the completed identity audit. Four predictor blocks:
genus prior, modern temperature/log rain, vegetation, LGM climate changes.
All 16 subsets, no tuning or model selection on held-out outcomes. This is a
new comparison on the matched sample, not an exact replay of older full9
environmental fits. Ridge on environmental slopes only, no intercept; genus
offsets and global frequencies are training-only, leave-one-key-out in train.
"""
from __future__ import annotations
import argparse, io, itertools, json, math
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import minimize
from scipy.special import logsumexp, softmax
from scripts.analysis.mois_independent_bhl_matched_turnover_20261206 import (
    BHL_SHA, PALETTE, PHOTO, source_data, external_sets, digest, assert_ok,
    get_wcvp_source, match_gbif_to_wcvp,
)
from scripts.analysis.mois_bhl_accepted_identity_guard_20261208 import (
    OLD, RECEIPT_SHA, guard_masks, losses, SOURCES,
)
ENV_SHA="4f5d8fc3a308482fc3645d796a779d1a4725c51ed2afbf6a06e61fd6213f3ee6"
ENV_FILE="all_current_GBIF_100km_cells_genus_breadth_entropy_ecology.csv.gz"
FEATURES=("temperature","log_precip","NPP","NDVI","log_AGB","LGM_temp","LGM_log_rain")
BLOCKS=("genus","modern_climate","vegetation","historical_climate")
COLS={1:[0,1],2:[2,3,4],3:[5,6]}
B=9999
SEED=20261208
RIDGE=.01

def env_grid(path,coords):
    assert_ok(digest(path)==ENV_SHA,"Environmental archive digest mismatch")
    with ZipFile(path) as z:
        recs=[n for n in z.namelist() if n.split("/")[-1]=="receipt.json"]
        assert_ok(len(recs)==1,"Ambiguous environmental receipt")
        rec=json.loads(z.read(recs[0]))
        files=[n for n in z.namelist() if n.split("/")[-1]==ENV_FILE]
        assert_ok(len(files)==1,"Missing environmental cell frame")
        b=z.read(files[0])
        import hashlib
        assert_ok(hashlib.sha256(b).hexdigest()==rec["numeric_outputs_sha256"][ENV_FILE],"Environmental inner digest mismatch")
    e=pd.read_csv(io.BytesIO(b),compression="gzip")
    assert_ok(len(e)==12295 and not e[["grid_x","grid_y"]].duplicated().any(),"Original complete environment support changed")
    x=pd.DataFrame({"grid_x":e.grid_x,"grid_y":e.grid_y,
      "temperature":e.present_temperature_C,"log_precip":np.log1p(e.present_precip_mm),
      "NPP":e.NPP_2001_2023_mean_kgC_m2_yr,"NDVI":e.MODIS_NDVI_2001_2021_mean,
      "log_AGB":np.log1p(e.ESA_AGB_woody_Mg_ha_2020),
      "LGM_temp":e.threeGCM_delta_temperature_C_median,"LGM_log_rain":e.threeGCM_delta_log_precip_median})
    assert_ok(np.isfinite(x[list(FEATURES)].to_numpy()).all(),"Nonfinite environment")
    d=coords[["grid_x","grid_y"]].merge(x,on=["grid_x","grid_y"],how="left",validate="one_to_one")
    a=d[list(FEATURES)].to_numpy(float)
    complete=np.isfinite(a).all(axis=1)
    assert_ok(complete.sum()==12295 and not np.isfinite(a[~complete]).any(),"Partial environment rows")
    return a,complete

def offsets(Y,g,train,genus):
    """For fit keys use LOO prior counts; for others use all training keys."""
    tr=np.flatnonzero(train); yt=Y[tr]; N=len(tr)
    assert_ok(N>1,"Training insufficient")
    count=yt.sum(axis=0); global_prior=(count+.5)/(N+2.)
    global_loo=(count[None,:]-yt+.5)/(N+1.)
    fit=global_loo.copy(); pred=np.tile(global_prior,(len(Y),1))
    if genus:
        for gg in np.unique(g[tr]):
            ix=np.flatnonzero(g[tr]==gg)
            c=yt[ix].sum(axis=0); n=len(ix)
            fit[ix]=(c[None,:]-yt[ix]+5*global_loo[ix])/(n-1+5.)
            pred[g==gg]=(c+5*global_prior)/(n+5.)
    assert_ok(np.allclose(fit.sum(axis=1),1) and np.allclose(pred.sum(axis=1),1),"Bad offset probabilities")
    return fit,pred

def standardize(X,train):
    # Missing complete-range summaries get the training mean, i.e. zero.
    ok=np.isfinite(X).all(axis=1)
    tx=X[train & ok]
    assert_ok(len(tx)>10,"Too little complete environment in training")
    mu=tx.mean(axis=0); sd=tx.std(axis=0)
    assert_ok((sd>1e-10).all(),"Constant feature")
    z=(X-mu)/sd
    z[~ok]=0
    return z

def fit_prob(X,Y,train,fitprior,predprior,columns):
    if not columns:return predprior.copy(),0.
    x=X[:,columns]; xt=x[train]; yt=Y[train]
    logoff=np.log(fitprior)
    def objective(v):
        b=v.reshape(len(columns),4)
        a=logoff+xt@b
        nll=np.mean(logsumexp(a,axis=1)-(a*yt).sum(axis=1))
        grad=xt.T@(softmax(a,axis=1)-yt)/len(yt)+RIDGE*b
        return nll+.5*RIDGE*np.sum(b*b),grad.ravel()
    o=minimize(objective,np.zeros(len(columns)*4),jac=True,method="L-BFGS-B",
               options={"maxiter":500,"gtol":1e-8,"ftol":1e-13})
    grad=float(np.max(np.abs(o.jac)))
    assert_ok(o.success and grad<2e-5,"Ridge fit failed: "+str(o.message)+" grad="+str(grad))
    p=softmax(np.log(predprior)+x@o.x.reshape(len(columns),4),axis=1)
    assert_ok(np.isfinite(p).all() and np.allclose(p.sum(axis=1),1),"Invalid prediction")
    return p,grad

def block_summary(cell_loss,coords,eligible,tag):
    """Loss tensor [cell,source,model,colour]. Shared within-sector draws."""
    k=coords.iloc[eligible].copy()
    k["bx"]=k.grid_x//5;k["by"]=k.grid_y//5
    ix,keys=pd.factorize(pd.MultiIndex.from_frame(k[["zone","bx","by"]]),sort=True)
    arr=np.zeros((len(keys),2,16,4))
    np.add.at(arr,ix,cell_loss)
    total=arr.sum(axis=0)
    rng=np.random.default_rng(SEED)
    sim=np.zeros((B,2,16,4))
    for zone in range(6):
        idx=np.flatnonzero(np.asarray(keys.get_level_values(0))==zone)
        if not len(idx):continue
        weights=rng.multinomial(len(idx),np.full(len(idx),1/len(idx)),size=B)
        sim+=np.einsum("bi,ismk->bsmk",weights,arr[idx],optimize=True)
    def interval(x):return [float(v) for v in np.quantile(x,[.025,.975])]
    def compare(a,b,mask,source,metric):
        obs=1-total[source,b,mask].sum()/total[source,a,mask].sum()
        draw=1-sim[:,source,b,:][:,mask].sum(axis=1)/sim[:,source,a,:][:,mask].sum(axis=1)
        return {"cohort":tag,"label_source":SOURCES[source],"metric":metric,
                "base_mask":a,"model_mask":b,"gain":float(obs),
                "fixed_loss_range":interval(draw)}
    rows=[]
    # Primary: full vs genus. Single blocks, unique leave-one-block-out, and
    # full vs global. White and chromatic-component MSE retain full proportions.
    contrasts=[(0,1,"genus"),(1,3,"modern_add"),(1,5,"vegetation_add"),(1,9,"LGM_add"),
               (1,15,"all_environment_add"),(13,15,"modern_last"),(11,15,"vegetation_last"),
               (7,15,"LGM_last"),(0,14,"environment_only"),(0,15,"full_vs_global")]
    for j in range(2):
        for a,b,name in contrasts:
            r=compare(a,b,np.arange(4),j,name)
            rows.append(r)
        for mask,name in [(np.array([0]),"white_component"),(np.arange(1,4),"chromatic_components")]:
            rows.append(compare(1,15,mask,j,name+"_all_environment_add"))
    # Four-block Shapley on absolute mean cell MSE, with conditional ranges.
    shp=[]
    L=total.mean(axis=-1)/len(eligible); S=sim.mean(axis=-1)
    # Use relative to global loss for comparable resampled estimates.
    for j in range(2):
        for b in range(4):
            obs=0.; draws=np.zeros(B)
            for mask in range(16):
                if mask&(1<<b):continue
                m=mask.bit_count(); w=math.factorial(m)*math.factorial(3-m)/math.factorial(4)
                obs+=w*(L[j,mask]-L[j,mask|(1<<b)])
                draws+=w*(S[:,j,mask]-S[:,j,mask|(1<<b)])
            shp.append({"cohort":tag,"label_source":SOURCES[j],"block":BLOCKS[b],
                        "absolute_MSE_gain":float(obs),
                        "gain_relative_global":float(obs/L[j,0]),
                        "fixed_loss_range_relative_global":interval(draws/S[:,j,0])})
        assert_ok(abs(sum(a["absolute_MSE_gain"] for a in shp if a["label_source"]==SOURCES[j])-(L[j,0]-L[j,15]))<1e-12,"Shapley closure")
    return rows,shp,len(keys)

def audit(sp,p,coords,parent_n,ext,identity,parent_ids,env,complete,tag,min_n,ref):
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
    assert_ok(M.nnz==len(q),"Duplicate incidences")
    n=np.asarray(M.sum(axis=1)).ravel()
    eligible=np.flatnonzero((n>=min_n)&(parent_n.reindex(ix,fill_value=0).to_numpy()>=100))
    assert_ok(len(s)==ref["common_native_keys"] and M.nnz==ref["common_native_incidences"] and len(eligible)==ref["eligible_parent_cells"],"Matched cohort drift")
    A=(sparse.diags(1/np.maximum(n,1))@M).tocsr()
    zone=coords.zone.to_numpy(int)
    zcount=np.column_stack([np.asarray(M[zone==z].sum(axis=0)).ravel() for z in range(6)])
    ids=identity.reindex(s.key).to_numpy(str)
    assert_ok(len(set(ids))==len(s) and all(a not in ("","nan","None","<NA>") for a in ids),"Accepted identity gate failed")
    g=s.genus.to_numpy(str)
    Y={name:np.eye(4)[[PALETTE.index(a) for a in s[name]]] for name in SOURCES}
    # Equal occupied-cell environmental means from complete native cells.
    den=np.asarray(M[complete].sum(axis=0)).ravel()
    X=np.divide(M[complete].T@env[complete],den[:,None],out=np.full((len(s),7),np.nan),where=den[:,None]>0)
    original=pd.read_csv(OLD/f"{tag}_transfer.csv").set_index(["zone","label_source"])
    errors=[]; sector=[]; gains=[]; fits=0; maxgrad=0.
    cell_loss=np.full((len(eligible),2,16,4),np.nan)
    # Fit once per source and model for a threshold, identical training
    # cohorts across thresholds; repeated here only for simplicity.
    for z in range(6):
        local=np.flatnonzero(zone[eligible]==z); target=eligible[local]
        if not len(target):continue
        test=zcount[:,z]>0
        train=guard_masks(test,ids,parent_ids[z])["parent_identity"]
        assert_ok(A[target][:,train].nnz==0,"Target label overlap")
        assert_ok(np.array_equal(train,~test),"Identity guard unexpectedly changes baseline")
        Z=standardize(X,train)
        for j,name in enumerate(SOURCES):
            yy=Y[name]; obs=A[target]@yy
            off={b:offsets(yy,g,train,bool(b)) for b in (0,1)}
            for mask in range(16):
                columns=[c for b,cs in COLS.items() if mask&(1<<b) for c in cs]
                pp,grad=fit_prob(Z,yy,train,*off[mask&1],columns)
                if columns:fits+=1;maxgrad=max(maxgrad,grad)
                pred=A[target]@pp
                dif=obs-pred
                loss=dif**2
                cell_loss[local,j,mask]=loss
                base=float(loss.mean())
                mean_error=float((dif.mean(axis=0)**2).mean())
                center=float(((dif-dif.mean(axis=0))**2).mean())
                assert_ok(abs(base-mean_error-center)<1e-12,"MSE decomposition failed")
                ll=float(-np.log(np.maximum((pp[test]*yy[test]).sum(axis=1),1e-300)).mean())
                sector.append({"cohort":tag,"zone":z,"label_source":name,"mask":mask,
                               "cells":len(target),"train_keys":int(train.sum()),
                               "test_keys":int(test.sum()),"cell_mse":base,
                               "mean_error_mse":mean_error,"centered_mse":center,
                               "species_logloss":ll,
                               "white_mse":float(loss[:,0].mean()),"chromatic_mse":float(loss[:,1:].mean())})
                if mask in (0,1):
                    old=original.loc[(z,name)]
                    err=abs(base-old["global_mse" if mask==0 else "genus_mse"])
                    assert_ok(err<1e-11,"Prior replay failed")
                    errors.append(float(err))
    assert_ok(len(errors)==2*len(original) and np.isfinite(cell_loss).all(),"Replay missing")
    contrasts,shp,blocks=block_summary(cell_loss,coords,eligible,tag)
    for r in contrasts:
        # Report sector signs for the total four-component MSE only.
        if "component" in r["metric"]:continue
        a=r["base_mask"];b=r["model_mask"];name=r["label_source"]
        ss={ (x["zone"],x["mask"]):x["cell_mse"] for x in sector if x["label_source"]==name}
        zs={x[0] for x in ss}
        r["improved_sectors"]=sum(ss[(z,b)]<ss[(z,a)] for z in zs)
        r["eligible_sectors"]=len(zs)
    pooled=[]
    for j,name in enumerate(SOURCES):
        for mask in range(16):
            ss=[x for x in sector if x["label_source"]==name and x["mask"]==mask]
            ncell=sum(x["cells"] for x in ss)
            a={k:sum(x["cells"]*x[k] for x in ss)/ncell for k in ("cell_mse","mean_error_mse","centered_mse","white_mse","chromatic_mse")}
            a["species_logloss"]=sum(x["test_keys"]*x["species_logloss"] for x in ss)/sum(x["test_keys"] for x in ss)
            pooled.append({"cohort":tag,"label_source":name,"mask":mask,**a})
    meta={"cohort":tag,"matched_keys":len(s),"incidences":M.nnz,"cells":len(eligible),
          "blocks":blocks,"keys_with_environment":int((den>0).sum()),
          "median_complete_fraction":float(np.median(den/np.asarray(M.sum(axis=0)).ravel())),
          "replayed_loss_values":len(errors),"max_replay_error":max(errors),
          "ridge_fits":fits,"max_gradient":maxgrad}
    return meta,sector,pooled,contrasts,shp

def self_test():
    yy=np.eye(4)[[0,1,2,0,1,3]]
    g=np.array(["A","A","B","A","B","C"]); t=np.array([1,1,1,0,0,0],bool)
    fp,pp=offsets(yy,g,t,True)
    assert np.allclose(fp[0],(yy[1]+5*(yy[1:3].sum(axis=0)+.5)/4)/6)
    p,grad=fit_prob(np.arange(12).reshape(6,2)/10.,yy,t,fp,pp,[0,1])
    assert np.allclose(p.sum(axis=1),1)
    # Held-out labels cannot affect fitted or predicted probabilities.
    yy2=yy.copy();yy2[~t]=yy2[~t][:,::-1]
    f2,p2=offsets(yy2,g,t,True)
    p3,_=fit_prob(np.arange(12).reshape(6,2)/10.,yy2,t,f2,p2,[0,1])
    assert np.array_equal(p,p3)
    print("BHL_ENVIRONMENT_SELF_TEST_PASS",flush=True)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--source",type=Path);ap.add_argument("--out",type=Path)
    ap.add_argument("--self-test",action="store_true")
    a=ap.parse_args();self_test()
    if a.self_test:return
    assert_ok(digest(OLD/"receipt.json")==RECEIPT_SHA,"Prior receipt drift")
    ref=json.loads((OLD/"receipt.json").read_text())
    for f,h in ref["output_sha256"].items():assert_ok(digest(OLD/f)==h,"Prior aggregate drift")
    assert_ok(digest(a.source/"BHL.csv.gz")==BHL_SHA,"BHL drift")
    e=pd.read_csv(a.source/"BHL.csv.gz",dtype=str,keep_default_na=False)
    assert_ok(len(e)==27095 and e.source_provider.eq("nhm_adept_bhl_2026").all(),"BHL rows drift")
    e=e.loc[e.trait_name.eq("flower_primary_color")]
    assert_ok(len(e)==21712,"BHL colour drift")
    sp,p,coords,parent_n=source_data(a.source)
    env,complete=env_grid(a.source/"ECOLOGY.zip",coords)
    nm,_,_=get_wcvp_source(a.source/"WCVP")
    identity=match_gbif_to_wcvp(sp,nm).set_index("key").wcvp_accepted_plant_name_id
    par=p.merge(coords,on=["grid_x","grid_y"],validate="many_to_one")
    par["accepted_id"]=par.specieskey.map(identity)
    assert_ok(par.accepted_id.notna().all(),"Parent ID missing")
    parent_ids={z:set(par.loc[par.zone.eq(z),"accepted_id"]) for z in range(6)}
    metas=[];sectors=[];pooled=[];contrasts=[];shapley=[]
    for name,fields in [("explicit_perianth",{"petal","corolla"}),("include_generic_flower",{"petal","corolla","flower"})]:
        ext,_=external_sets(e,fields)
        for threshold in (20,50):
            tag=f"{name}_{threshold}"
            m,s,r,c,h=audit(sp,p,coords,parent_n,ext,identity,parent_ids,env,complete,tag,threshold,ref["cohorts"][name]["thresholds"][str(threshold)])
            metas.append(m);sectors.extend(s);pooled.extend(r);contrasts.extend(c);shapley.extend(h)
            print("COHORT",tag,json.dumps(m),flush=True)
    assert_ok(sum(m["replayed_loss_values"] for m in metas)==92,"Replay count")
    a.out.mkdir(parents=True,exist_ok=False)
    for name,rows in [("cohorts",metas),("sector",sectors),("pooled",pooled),("contrasts",contrasts),("shapley",shapley)]:
        pd.DataFrame(rows).to_csv(a.out/f"{name}.csv",index=False)
    report={"status":"COMPLETE_BHL_ENVIRONMENT_TRANSFER","cohorts":metas,
            "environment_sha256":ENV_SHA,"complete_grid_cells":int(complete.sum()),"predictors":FEATURES,
            "block_mask_bits":BLOCKS,"ridge":RIDGE,"fit_intercept":False,
            "contrasts":contrasts,"shapley":shapley,"pooled":pooled,
            "bootstrap":{"draws":B,"seed":SEED,"fixed_loss":True,"within_sector":True,"block_km":500,"refits":False},
            "same_target_memberships":True,"source_labels_changed":False,
            "files_sha256":{f.name:digest(f) for f in sorted(a.out.glob("*.csv"))}}
    (a.out/"receipt.json").write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False,default=int)+"\n")
    # Log full-precision core results, with pooled and Shapley separately.
    print("MOIS_BHL_ENVIRONMENT_RESULT",json.dumps({k:v for k,v in report.items() if k!="pooled"},sort_keys=True,allow_nan=False,default=int),flush=True)
    print("MOIS_BHL_ENVIRONMENT_POOLED",json.dumps(pooled,sort_keys=True,allow_nan=False,default=int),flush=True)

if __name__=="__main__":main()
