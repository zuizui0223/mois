#!/usr/bin/env python3
"""New northern-sector generic-colour transfer target, not global PASS.
Exact Baseflor workbook and prior BHL-disjoint support. No threshold tuning.
Two primary weightings, two four-class sources, two constrained tree nulls.
All eight tests Holm adjusted. Labels/memberships fixed; refit each mapping.
"""
import argparse,hashlib,io,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scripts.analysis.mois_independent_flora_support_20261209 import (
    BASEFLOR_SHA,baseflor_value,resolve,BHL_SHA,PALETTE,PHOTO,source_data,
    digest,assert_ok,get_wcvp_source,match_gbif_to_wcvp,read_tree,memberships,
    guard_masks,LAGS,GUARD,inspect,self_test as source_test)
from scripts.analysis.mois_taxonomy_preserving_tree_null_20261209 import (
    groups,permute,check_perm,prepare_fold,scale,predict,losses,holm,
    NULLS,NREP,SEED,paths_for,kernels,labels,K,REPS,SLICES,
    self_test as tree_test)
from scripts.analysis.mois_signed_lineage_transfer_20261209 import label_fit

QUAL=Path("results/source_receipts/mois_independent_flora_support_20261209_log_receipt.json")
QUAL_ZIP_SHA="a3737634abcf0e2450418a4a6cf5e4521caad09d47fb4093052a2d0dbdcece4f"
ZONES=(0,2,4)
MODELS=("zero","taxonomy","taxonomy_scaled","taxonomy_phylogeny")
COMPS=(("zero","taxonomy"),("zero","taxonomy_phylogeny"),("taxonomy","taxonomy_phylogeny"),("taxonomy_scaled","taxonomy_phylogeny"))
SOURCES=("photo4","external4")
WEIGHTS=("pooled_edges","equal_sector")
RI=[REPS.index(x) for x in SOURCES]
BOOT=4999

def archived_identities(path,qual):
    assert_ok(digest(path)==QUAL_ZIP_SHA,"Qualification archive hash")
    frames={}
    with ZipFile(path) as z:
        assert_ok(z.testzip() is None,"Qualification ZIP CRC")
        for name,h in qual["files_sha256"].items():
            members=[x for x in z.namelist() if x.rsplit("/",1)[-1]==name]
            assert_ok(len(members)==1,"Qualification member count")
            b=z.read(members[0]);assert_ok(hashlib.sha256(b).hexdigest()==h,"Qualification member hash: "+name)
            if name=="qualified_tip_identity.csv":
                a=pd.read_csv(io.BytesIO(b),dtype=str,keep_default_na=False)
                frames[name]=a.loc[a.frame.eq("full_exact_workbook")].sort_values("key").reset_index(drop=True)
    return frames["qualified_tip_identity.csv"]

def reconstruct(src,qual):
    assert_ok(digest(src/"baseflor.xlsx")==BASEFLOR_SHA,"Baseflor exact workbook")
    assert_ok(digest(src/"BHL.csv.gz")==BHL_SHA,"Prior BHL hash")
    old=pd.read_csv(src/"BHL.csv.gz",dtype=str,keep_default_na=False)
    assert_ok(len(old)==27095,"BHL rows")
    prior_names=set(old.loc[old.trait_name.eq("flower_primary_color"),"accepted_species"])
    sp,p,coords,parent_n=source_data(src);tips,ed=read_tree(src)
    nm,_,_=get_wcvp_source(src/"WCVP")
    ids=match_gbif_to_wcvp(sp,nm).set_index("key").wcvp_accepted_plant_name_id
    nm=nm.loc[nm.wcvp_match_state.eq("unique_exact_name_to_accepted_id")&nm.wcvp_accepted_plant_name_id.ne(""),["source_species_exact_binomial","wcvp_accepted_plant_name_id"]].drop_duplicates()
    n=nm.groupby("source_species_exact_binomial").wcvp_accepted_plant_name_id.nunique()
    nm=nm.loc[nm.source_species_exact_binomial.isin(n.index[n.eq(1)])]
    prior_ids=set(nm.loc[nm.source_species_exact_binomial.isin(prior_names),"wcvp_accepted_plant_name_id"])
    assert_ok(len(prior_names)==7966 and len(prior_ids)==5453,"Prior overlap reference drift")
    raw=pd.read_excel(src/"baseflor.xlsx",sheet_name="baseflor",dtype=str).fillna("")
    q=raw.loc[raw.rang_taxinomique.eq("esp")&raw.couleur_fleur.ne("")]
    x=resolve(list(zip(q.nomH,q.couleur_fleur)),baseflor_value)
    uniq=sp.loc[~sp.species.duplicated(keep=False)].copy()
    uniq["photo"]=uniq.source_hue9.map(PHOTO);uniq["accepted_id"]=uniq.key.map(ids)
    m=uniq.merge(x,on="species",how="inner",validate="one_to_one")
    common=m.loc[m.external_status.eq("single")&m.photo.notna()&m.key.isin(set(p.specieskey))].copy()
    assert_ok(len(common)==1511 and common.accepted_id.notna().all(),"Native common frame")
    q=common.loc[~common.species.isin(prior_names)&~common.accepted_id.isin(prior_ids)&~common.accepted_id.duplicated(keep=False)]
    assert_ok(len(q)==923,"New native keys")
    s=q.merge(tips[["tip","binomial","family"]],left_on="species",right_on="binomial",validate="one_to_one").sort_values("key").reset_index(drop=True)
    assert_ok(len(s)==686 and s.accepted_id.is_unique,"Exact-tip frame")
    assert_ok(not s.species.isin(prior_names).any() and not s.accepted_id.isin(prior_ids).any(),"BHL identity overlap")
    frozen=archived_identities(src/"qualification.zip",qual)
    cur=pd.DataFrame({"provider":"baseflor_2023_10","frame":"full_exact_workbook","key":s.key.astype(str),"species":s.species,
                      "wcvp_id":s.accepted_id.astype(str),"tip":s.tip.astype(str),"family":s.family,"genus":s.genus}).sort_values("key").reset_index(drop=True)
    assert_ok(cur.astype(str).equals(frozen[cur.columns].astype(str)),"Exact qualified identity CSV replay")
    par=p.copy();par["id"]=par.specieskey.map(ids);assert_ok(par.id.notna().all(),"Parent ID")
    ix=pd.MultiIndex.from_frame(coords[["grid_x","grid_y"]])
    par["cell"]=ix.get_indexer(pd.MultiIndex.from_frame(par[["grid_x","grid_y"]]))
    assert_ok((par.cell>=0).all(),"Parent cell")
    par["zone"]=coords.zone.to_numpy()[par.cell.to_numpy()]
    parent=par[["id","cell","zone"]].drop_duplicates()
    r,f=inspect(s,p,coords,parent_n,parent,ids,"baseflor_2023_10","full_exact_workbook")
    oldr=next(x for x in qual["support"] if x["frame"]=="full_exact_workbook")
    oldf=[x for x in qual["folds"] if x["frame"]=="full_exact_workbook"]
    assert_ok(r==oldr and f==oldf,"Complete qualification support replay")
    assert_ok([x["zone"] for x in f if x["structural_pass"]]==list(ZONES),"Northern support")
    return s,p,coords,parent_n,parent,ids,ed,r,f

def edge_frame(s,p,coords,parent_n):
    M,n,elig,A=memberships(s,p,coords,parent_n)
    xy=coords[["grid_x","grid_y"]].to_numpy(int);zone=coords.zone.to_numpy(int)
    loc={tuple(xy[i]):int(i) for i in elig};rows=[]
    for i in elig:
        for axis in (0,1):
            js=[loc.get((xy[i,0]+(l if axis==0 else 0),xy[i,1]+(l if axis==1 else 0))) for l in LAGS]
            js=[j if j is not None and zone[j]==zone[i] else None for j in js]
            common=all(j is not None for j in js)
            for l,j in zip(LAGS,js):
                if j is not None:rows.append((int(i),int(j),l,int(zone[i]),common))
    e=pd.DataFrame(rows,columns=["i","j","lag","zone","anchor"])
    assert_ok(len(e)==3948 and int(e.anchor.sum())==225 and set(e.zone)==set(ZONES),"Edge support")
    i=e.i.to_numpy(int);j=e.j.to_numpy(int);D=(A[i]-A[j]).toarray()
    cap=abs(D).sum(axis=1)/2
    assert_ok(np.max(abs(D.sum(axis=1)))<1e-12,"Membership closure")
    block=pd.factorize(pd.MultiIndex.from_arrays([xy[:,0]//5,xy[:,1]//5]),sort=True)[0]
    e["bi"]=block[i];e["bj"]=block[j]
    return M,A,elig,e,D,cap,zone,xy

def strict_folds(s,M,A,e,D,cap,zone,xy,parent,ids,Ytip,C,oldfolds):
    a=ids.reindex(s.key).to_numpy(str)
    zcounts=np.column_stack([np.asarray(M[zone==z].sum(axis=0)).ravel() for z in range(6)])
    parent_by_cell=parent.groupby("cell")["id"].agg(set)
    parent_by_sector={z:set(parent.loc[parent.zone==z,"id"]) for z in range(6)}
    fds=[];meta=[];maxerr=0.
    for z in ZONES:
        te=np.flatnonzero(e.zone.to_numpy()==z)
        target=np.unique(e.iloc[te][["i","j"]].to_numpy(int))
        pos=xy[target];rep=np.concatenate([pos,pos+[348,0],pos-[348,0]])
        near=cKDTree(rep).query(xy,p=np.inf)[0]<=GUARD
        banned=set(parent_by_sector[z])
        for cell in np.flatnonzero(near):
            if cell in parent_by_cell.index:banned.update(parent_by_cell.loc[cell])
        train=guard_masks(zcounts[:,z]>0,a,banned)["parent_identity"]
        t=np.flatnonzero(train)
        old=next(x for x in oldfolds if x["zone"]==z)
        assert_ok(len(t)==old["train_keys"] and len(te)==old["pairs"] and len(target)==old["target_endpoint_cells"],"Fold replay")
        assert_ok(A[target][:,train].nnz==0 and not set(a[train])&banned,"Donor guard")
        tax=sum(C[k]/scale(C[k],t) for k in ("species","genus","family"))
        fd=prepare_fold(t,Ytip,D,te,cap,tax);fd["zone"]=z;fd["train_mask"]=train
        fds.append(fd)
        meta.append({"zone":z,"train_keys":len(t),"test_pairs":len(te),"target_endpoint_cells":len(target)})
    return fds,meta

def fit_real(fds,meta,D,Ytip,C,cap):
    maxerr=0.
    for fd,row in zip(fds,meta):
        te=fd["te"];t=fd["t"];tax=fd["base"]
        # Compare original primal implementation to centered dual solver.
        primal,_=label_fit(D,Ytip,fd["train_mask"],te,C,cap[te])
        assert_ok(np.max(abs(primal[:,1]))<1e-10,"Identity leaked")
        matrices=[tax,tax*(4/3),tax+C["branch"]/scale(C["branch"],t)]
        preds=np.stack([np.zeros_like(primal[:,0])]+[predict(x,fd) for x in matrices],axis=1)
        err=float(np.max(abs(preds-primal[:,[0,2,4,5]])))
        assert_ok(err<1e-9,"Primal/dual signed prediction mismatch")
        maxerr=max(maxerr,err);fd["preds"]=preds;row["primal_dual_max_error"]=err
    return maxerr

def aggregate(loss,e,weight):
    if weight=="pooled_edges":return loss.mean(axis=0)
    if weight=="equal_sector":return np.stack([loss[e.zone.to_numpy()==z].mean(axis=0) for z in sorted(set(e.zone))]).mean(axis=0)
    raise ValueError(weight)

def resample_loss(loss,e):
    # Pair weights: one shared exponential draw per 500-km endpoint block.
    # Equal-sector means are computed separately in every draw.
    b=e[["bi","bj"]].to_numpy(int);vals=np.unique(b)
    bi=np.searchsorted(vals,b[:,0]);bj=np.searchsorted(vals,b[:,1]);z=e.zone.to_numpy()
    keys=pd.MultiIndex.from_arrays([z,np.minimum(bi,bj),np.maximum(bi,bj)])
    ix,unique=pd.factorize(keys,sort=True)
    a=np.zeros((len(unique),)+loss.shape[1:]);np.add.at(a,ix,loss)
    counts=np.bincount(ix,minlength=len(unique))
    zz=np.asarray(unique.get_level_values(0));u=np.asarray(unique.get_level_values(1));v=np.asarray(unique.get_level_values(2))
    rng=np.random.default_rng(SEED);out={k:np.empty((BOOT,)+loss.shape[1:]) for k in WEIGHTS}
    for k in range(0,BOOT,100):
        n=min(BOOT-k,100);w=rng.exponential(1.,size=(n,len(vals)))
        W=w[:,u]*np.where(u[None,:]==v[None,:],1.,w[:,v])
        num=np.einsum("bi,ims->bms",W,a,optimize=True);den=W@counts
        out["pooled_edges"][k:k+n]=num/den[:,None,None]
        parts=[]
        for zone in sorted(set(z)):
            mask=zz==zone;num=np.einsum("bi,ims->bms",W[:,mask],a[mask],optimize=True);den=W[:,mask]@counts[mask]
            parts.append(num/den[:,None,None])
        out["equal_sector"][k:k+n]=np.mean(parts,axis=0)
    return out,len(vals)

def gain_summary(loss,e):
    sim,nb=resample_loss(loss,e);rows=[]
    for w in WEIGHTS:
        a=aggregate(loss,e,w)
        for b,m in COMPS:
            i=MODELS.index(b);j=MODELS.index(m)
            for k,rep in enumerate(SOURCES):
                g=1-a[j,k]/a[i,k];q=1-sim[w][:,j,k]/sim[w][:,i,k]
                rows.append({"weighting":w,"representation":rep,"base":b,"model":m,"pairs":len(e),"blocks":nb,
                    "base_mse":float(a[i,k]),"model_mse":float(a[j,k]),"gain":float(g),
                    "fixed_loss_lo":float(np.quantile(q,.025)),"fixed_loss_hi":float(np.quantile(q,.975))})
    return rows

def genus_cell(s,A,elig,zone,Ytip,fds):
    # Separately report previous 0.5-global / 5-pseudocount genus-prior
    # cell composition task on same strict donor sets, no null fitting.
    g=s.genus.to_numpy(str);rows=[]
    for fd in fds:
        z=fd["zone"];t=fd["t"];target=elig[zone[elig]==z]
        assert_ok(A[target][:,t].nnz==0,"Cell donor overlap")
        for rep in SOURCES:
            Y=Ytip[:,SLICES[rep]]
            pi=(Y[t].sum(axis=0)+.5)/(len(t)+2)
            pred=np.tile(pi,(len(s),1))
            for gg in np.unique(g[t]):
                tr=t[g[t]==gg];pred[g==gg]=(Y[tr].sum(axis=0)+5*pi)/(len(tr)+5)
            obs=A[target]@Y
            gl=float(((obs-pi)**2).mean());ge=float(((obs-A[target]@pred)**2).mean())
            rows.append({"zone":z,"representation":rep,"cells":len(target),"global_mse":gl,"genus_mse":ge,"gain":1-ge/gl})
    total=[]
    for rep in SOURCES:
        r=[x for x in rows if x["representation"]==rep]
        for w in WEIGHTS:
            weights=np.array([x["cells"] if w=="pooled_edges" else 1 for x in r])
            a=np.average([x["global_mse"] for x in r],weights=weights);b=np.average([x["genus_mse"] for x in r],weights=weights)
            total.append({"representation":rep,"weighting":"pooled_cells" if w=="pooled_edges" else w,"global_mse":float(a),"genus_mse":float(b),"gain":float(1-b/a)})
    return rows,total

def null_permutations(s,C,fds):
    # Qualify actual branch covariance mobility before opening predictions
    # under the null mappings. Do not select or drop any of the 199 draws.
    g,f,bs,ex,split=groups(s);N=len(s);branch=C["branch"];norm=np.linalg.norm(branch)
    ps={};mob=[]
    for ni,mode in enumerate(NULLS):
        rng=np.random.default_rng(SEED+ni);perms=[];hashes=set();moved=[];diff=[];cross={z:[] for z in ZONES}
        for _ in range(NREP):
            p=permute(rng,N,bs,ex,mode);check_perm(p,g,f)
            perms.append(p);hashes.add(hashlib.sha256(p.astype("<i8").tobytes()).hexdigest())
            moved.append(int((p!=np.arange(N)).sum()))
            cb=branch[np.ix_(p,p)];diff.append(float(np.linalg.norm(cb-branch)/norm))
            for fd in fds:
                te=np.flatnonzero(np.any(fd["D"]!=0,axis=0));tr=fd["t"]
                cross[fd["zone"]].append(int(np.count_nonzero(abs(cb[np.ix_(te,tr)]-branch[np.ix_(te,tr)])>1e-10)))
        assert_ok(len(hashes)>1 and any(x>1e-12 for x in diff),"Null kernel invariant")
        ps[mode]=perms
        mob.append({"null":mode,"tips":N,"groups":len(bs),"singleton_groups":sum(len(b)==1 for b in bs),
            "within_mobile_tips":sum(len(b) for b in bs if len(b)>1),"exchangeable_block_tips":sum(len(b) for v in ex for b in v),
            "split_source_genera":len(split),"unique_permutations":len(hashes),"mean_moved":float(np.mean(moved)),
            "mean_relative_kernel_change":float(np.mean(diff)),"changed_kernel_draws":int(np.count_nonzero(np.array(diff)>1e-12)),
            "cross_covariance_by_sector":[{"zone":z,"changed_draws":int(np.count_nonzero(cross[z])),"mean_changed_entries":float(np.mean(cross[z]))} for z in ZONES]})
    return ps,mob

def null_test(ps,C,fds,Y,e,loss):
    branch=C["branch"];draw_rows=[];summary=[]
    for mode,perms in ps.items():
        vals=np.empty((len(perms),len(WEIGHTS),len(SOURCES)))
        for k,p in enumerate(perms):
            cb=branch[np.ix_(p,p)];out=np.full((len(e),len(SOURCES)),np.nan)
            for fd in fds:
                te=fd["te"]
                pr=predict(fd["base"]+cb/scale(cb,fd["t"]),fd)
                out[te]=losses(pr,Y[te])[:,RI]
            assert_ok(np.isfinite(out).all(),"Null prediction missing")
            for i,w in enumerate(WEIGHTS):
                vals[k,i]=aggregate(out,e,w)
                for j,rep in enumerate(SOURCES):
                    draw_rows.append({"null":mode,"draw":k+1,"weighting":w,"representation":rep,"mse":float(vals[k,i,j])})
            if (k+1)%50==0:print("NULL_PROGRESS",mode,k+1,flush=True)
        for i,w in enumerate(WEIGHTS):
            a=aggregate(loss,e,w)
            for j,rep in enumerate(SOURCES):
                b=float(a[2,j]);r=float(a[3,j]);v=vals[:,i,j];g=1-v/b;obs=1-r/b
                n=int((v<=r+1e-14).sum())
                summary.append({"null":mode,"weighting":w,"representation":rep,"draws":len(v),"pairs":len(e),
                    "baseline_mse":b,"real_mse":r,"real_gain":obs,"null_mean_gain":float(g.mean()),
                    "null_lo_gain":float(np.quantile(g,.025)),"null_hi_gain":float(np.quantile(g,.975)),
                    "excess_gain":float(obs-g.mean()),"null_better_or_equal":n,"p_raw":(1+n)/(len(v)+1)})
    assert_ok(len(summary)==8,"Primary family")
    for x,p in zip(summary,holm([x["p_raw"] for x in summary])):x["p_holm8"]=float(p)
    return draw_rows,summary

def self_test():
    source_test();tree_test()
    e=pd.DataFrame({"zone":[0,0,2,4],"bi":[1,1,3,5],"bj":[2,2,3,6]})
    x=np.arange(1,5,dtype=float)[:,None,None]
    assert_ok(aggregate(x,e,"pooled_edges").item()==2.5,"Pooled test")
    assert_ok(abs(aggregate(x,e,"equal_sector").item()-(1.5+3+4)/3)<1e-12,"Sector weighting test")
    sim,n=resample_loss(np.ones((4,4,2))*.1,e)
    assert_ok(all(np.allclose(a,.1) for a in sim.values()),"Constant loss resampling")
    print("BASEFLOR_NORTH_SELF_TEST_PASS",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--source",type=Path);ap.add_argument("--out",type=Path);ap.add_argument("--self-test",action="store_true");a=ap.parse_args()
    self_test()
    if a.self_test:return
    qual=json.loads(QUAL.read_text());assert_ok(qual["status"]=="COMPLETE_SOURCE_QUALIFICATION" and not qual["prediction_outcomes_opened"],"Qualification receipt")
    s,p,coords,parent_n,parent,ids,ed,support,oldfolds=reconstruct(a.source,qual)
    M,A,elig,e,D,cap,zone,xy=edge_frame(s,p,coords,parent_n)
    assert_ok({str(l*100):int((e.lag==l).sum()) for l in LAGS}==support["pairs_by_lag"],"Lag counts")
    P,w,_=paths_for(s.tip.to_numpy(),ed);C=kernels(s,P,w)
    y=labels(s);Ytip=np.column_stack([np.eye(K[r])[y[r]] for r in REPS]);Y=D@Ytip
    for sl in SLICES.values():
        assert_ok(np.max(abs(Y[:,sl].sum(axis=1)))<1e-10 and np.all(abs(Y[:,sl]).sum(axis=1)/2<=cap+1e-10),"Colour contrast geometry")
    fds,foldmeta=strict_folds(s,M,A,e,D,cap,zone,xy,parent,ids,Ytip,C,oldfolds)
    ps,mob=null_permutations(s,C,fds)
    print("BASEFLOR_MOBILITY",json.dumps(mob),flush=True)
    maxerr=fit_real(fds,foldmeta,D,Ytip,C,cap)
    preds=np.full((len(e),len(MODELS),Y.shape[1]),np.nan)
    for fd in fds:preds[fd["te"]]=fd["preds"]
    assert_ok(np.isfinite(preds).all(),"Predictions incomplete")
    loss=np.stack([((preds[:,:,SLICES[r]]-Y[:,None,SLICES[r]])**2).mean(axis=2) for r in SOURCES],axis=2)
    pooled=gain_summary(loss,e);sector=[];direction=[]
    for rep in SOURCES:
        j=SOURCES.index(rep);sl=SLICES[rep]
        for model in MODELS:
            i=MODELS.index(model)
            for z in ZONES:
                m=e.zone.to_numpy()==z;obs=Y[m,sl];pr=preds[m,i,sl];nz=abs(obs)>1e-12
                sector.append({"zone":z,"representation":rep,"model":model,"pairs":int(m.sum()),"mse":float(loss[m,i,j].mean()),
                  "sign_accuracy":float(((np.sign(pr)==np.sign(obs))&nz&(abs(pr)>1e-12)).sum()/nz.sum()) if nz.any() else None,
                  "nonzero_components":int(nz.sum()),"observed_tv":float(abs(obs).sum(axis=1).mean()/2),
                  "predicted_tv":float(abs(pr).sum(axis=1).mean()/2)})
    cell,cell_summary=genus_cell(s,A,elig,zone,Ytip,fds)
    draws,summary=null_test(ps,C,fds,Y,e,loss)
    # Common anchors are a descriptive restricted support, not extra tests.
    anchors=e.anchor.to_numpy(bool);anchor_rows=[]
    for rep in SOURCES:
        j=SOURCES.index(rep)
        for z in sorted(set(e.zone[anchors])):
            mask=anchors&(e.zone.to_numpy()==z)
            a0=loss[mask].mean(axis=0)
            anchor_rows.append({"zone":int(z),"representation":rep,"pairs":int(mask.sum()),"taxonomy_scaled_mse":float(a0[2,j]),"taxonomy_phylogeny_mse":float(a0[3,j]),"gain":float(1-a0[3,j]/a0[2,j])})
    a.out.mkdir(parents=True,exist_ok=False)
    for name,rows in [("folds",foldmeta),("pooled",pooled),("sector",sector),("genus_cells",cell),("genus_cell_summary",cell_summary),("null_draws",draws),("null_summary",summary),("mobility",mob),("anchors",anchor_rows)]:
        pd.DataFrame(rows).to_csv(a.out/f"{name}.csv",index=False)
    report={"status":"COMPLETE_BASEFLOR_NORTHERN_REPLICATION","global_six_sector_gate":"HOLD_UNCHANGED",
        "support":support,"folds":foldmeta,"qualified_identities_exact_replay":True,"qualification_archive_byte_verified":True,
        "primal_dual_max_error":maxerr,"pooled":pooled,"sector":sector,"genus_cells":cell,"genus_cell_summary":cell_summary,
        "null_summary":summary,"mobility":mob,"anchors":anchor_rows,"draws_per_null":NREP,"bootstrap_draws":BOOT,
        "primary_holm_tests":8,"source_labels_changed":False,"source_is_generic_flower":True,"independent_distribution_source":False,
        "files_sha256":{f.name:digest(f) for f in sorted(a.out.glob("*.csv"))}}
    (a.out/"receipt.json").write_text(json.dumps(report,indent=2,allow_nan=False,default=int)+"\n")
    print("MOIS_BASEFLOR_NORTH_RESULT",json.dumps(report,allow_nan=False,default=int),flush=True)
if __name__=="__main__":main()
