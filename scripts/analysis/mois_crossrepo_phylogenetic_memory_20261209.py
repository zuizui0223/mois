#!/usr/bin/env python3
"""MOIS x turnover x CHUN bridge: fixed TPL backbone, exact tip matches only.
No grafting, no pigment/gene inference, no modification of other repositories.
Family-specific rank association uses all unordered pairs of broad-class
mismatch, as in the turnover trait-memory gradient (different trait metric).
Geographic analysis is on the tree-matched subset, not the original BHL support.
"""
import argparse,json,math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata,spearmanr
from scripts.analysis.mois_independent_bhl_matched_turnover_20261206 import (
 BHL_SHA,PALETTE,PHOTO,source_data,external_sets,digest,assert_ok,get_wcvp_source,match_gbif_to_wcvp)
from scripts.analysis.mois_bhl_accepted_identity_guard_20261208 import guard_masks
B=999
SEED=20261209
TIP_COUNT=74529
def read_tree(root):
    t=pd.read_csv(root/"tips.csv",dtype={"species":str,"family":str,"genus":str,"group":str})
    e=pd.read_csv(root/"edges.csv")
    assert_ok(len(t)==TIP_COUNT and t.species.is_unique and t.tip.is_unique,"TPL tips gate")
    assert_ok(len(e)==149000 and e.child.is_unique and np.isfinite(e.length).all() and e.length.ge(0).all(),"TPL edge gate")
    t["binomial"]=t.species.str.replace("_"," ",regex=False)
    assert_ok(t.binomial.is_unique and t.family.notna().all(),"TPL name normalization")
    return t,e
def paths_for(tips,e):
    parent={int(r.child):(int(r.parent),i) for i,r in enumerate(e.itertuples(index=False))}
    roots=set(e.parent)-set(e.child);assert_ok(len(roots)==1,"Root gate")
    root=next(iter(roots)); row=[];col=[]
    for j,tip in enumerate(tips):
        node=int(tip); seen=set()
        while node!=root:
            assert_ok(node not in seen and node in parent,"Broken tree")
            seen.add(node); node,i=parent[node];row.append(i);col.append(j)
    P=sparse.csr_matrix((np.ones(len(row)),(row,col)),shape=(len(e),len(tips)))
    n=np.asarray(P.sum(axis=1)).ravel(); use=(n>0)&(n<len(tips))
    P=P[use]; w=e.length.to_numpy(float)[use]
    PW=P.multiply(w[:,None]).tocsr()
    h=np.asarray(PW.sum(axis=0)).ravel()
    D=h[:,None]+h[None,:] - 2*(P.T@PW).toarray()
    assert_ok(D.min()>-1e-7 and np.max(abs(np.diag(D)))<1e-7,"Distance identity")
    D=np.maximum(D,0);np.fill_diagonal(D,0)
    return P,w,D
def rho_mismatch(xrank,Y,i,j):
    d=(Y[i]!=Y[j]).astype(float); centered=d-d.mean()
    den=np.linalg.norm(centered)
    return float(xrank@centered/den) if den>0 else np.nan
def memory(s,D,tag):
    rng=np.random.default_rng(SEED)
    rows=[]; sims={name:[] for name in ("photo","external")};gsims={name:[] for name in sims}
    for fam in sorted(s.family.unique()):
        idx=np.flatnonzero(s.family.to_numpy()==fam)
        if len(idx)<20:continue
        i,j=np.triu_indices(len(idx),1); dist=D[np.ix_(idx,idx)][i,j]
        rank=rankdata(dist);rank-=rank.mean();nr=np.linalg.norm(rank)
        if nr==0:continue
        rank/=nr
        hues={name:s[name].to_numpy()[idx] for name in sims}
        if any(len(set(y))<2 for y in hues.values()):continue
        g=s.genus.to_numpy()[idx];groups=[np.flatnonzero(g==a) for a in np.unique(g)]
        perm=np.stack([rng.permutation(len(idx)) for _ in range(B)])
        within=np.tile(np.arange(len(idx)),(B,1))
        for group in groups:
            for b in range(B):within[b,group]=rng.permutation(group)
        for name,y in hues.items():
            obs=rho_mismatch(rank,y,i,j)
            nu=np.array([rho_mismatch(rank,y[p],i,j) for p in perm])
            ng=np.array([rho_mismatch(rank,y[p],i,j) for p in within])
            assert_ok(np.isfinite(nu).all() and np.isfinite(ng).all(),"Nonfinite permutation")
            sims[name].append(nu);gsims[name].append(ng)
            rows.append({"cohort":tag,"family":fam,"label_source":name,"tips":len(idx),"pairs":len(i),
             "genera":len(groups),"rho":obs,"family_shuffle_mean":float(nu.mean()),
             "genus_shuffle_mean":float(ng.mean()),"genus_residual":obs-float(ng.mean())})
    summary=[]
    if not rows:return rows,summary
    for name in sims:
        a=[r for r in rows if r["label_source"]==name]
        obs=float(np.mean([r["rho"] for r in a]));n=np.array(sims[name]).mean(axis=0);ng=np.array(gsims[name]).mean(axis=0)
        summary.append({"cohort":tag,"label_source":name,"families":len(a),"family_tips":sum(r["tips"] for r in a),
          "mean_rho":obs,"median_rho":float(np.median([r["rho"] for r in a])),
          "positive_families":sum(r["rho"]>0 for r in a),"global_family_shuffle_mean":float(n.mean()),
          "global_family_shuffle_p_upper":float((1+(n>=obs).sum())/(B+1)),
          "genus_shuffle_mean":float(ng.mean()),"genus_residual":obs-float(ng.mean()),
          "genus_shuffle_p_upper":float((1+(ng>=obs).sum())/(B+1)),
          "loo_min_mean":float(min((sum(r["rho"] for r in a)-r["rho"])/(len(a)-1) for r in a)) if len(a)>1 else None})
    return rows,summary
def geographic(s,p,coords,parent_n,P,w,D,ids_by_key,parent_ids,tag):
    q=p.loc[p.specieskey.isin(s.key)]
    ix=pd.MultiIndex.from_frame(coords[["grid_x","grid_y"]])
    ii=ix.get_indexer(pd.MultiIndex.from_frame(q[["grid_x","grid_y"]]))
    jj=pd.Index(s.key).get_indexer(q.specieskey)
    M=sparse.csr_matrix((np.ones(len(q)),(ii,jj)),shape=(len(coords),len(s)))
    assert_ok(M.nnz==len(q),"Incidence duplicate")
    n=np.asarray(M.sum(axis=1)).ravel()
    A=(sparse.diags(1/np.maximum(n,1))@M).tocsr()
    zone=coords.zone.to_numpy(int);xy=coords[["grid_x","grid_y"]].to_numpy(int)
    eligible=np.flatnonzero((n>=20)&(parent_n.reindex(ix,fill_value=0).to_numpy()>=100))
    loc={tuple(xy[i]):i for i in eligible}; U=A@P.T
    Y={name:np.eye(4)[[PALETTE.index(a) for a in s[name]]] for name in ("photo","external")}
    turns=[]
    for lag in (1,2,5,10,20):
        pairs=[]
        for i in eligible:
            for dx,dy in ((lag,0),(0,lag)):
                j=loc.get((xy[i,0]+dx,xy[i,1]+dy))
                if j is not None and zone[j]==zone[i]:pairs.append((i,j))
        if not pairs:continue
        i,j=np.array(pairs).T
        ds=A[i]-A[j]; st=np.asarray(abs(ds).sum(axis=1)).ravel()/2
        den=np.asarray((U[i]+U[j])@w).ravel(); num=np.asarray(abs(U[i]-U[j])@w).ravel()
        assert_ok((den>0).all(),"Phylogenetic denominator zero")
        pt=num/den
        for name,y in Y.items():
            ct=np.abs(ds@y).sum(axis=1)/2
            turns.append({"cohort":tag,"label_source":name,"lag_km":100*lag,"pairs":len(i),
                "species_TV":float(st.mean()),"branch_weighted_TV":float(pt.mean()),
                "colour_TV":float(ct.mean()),"rho_phylo_colour":float(spearmanr(pt,ct).statistic),
                "rho_species_colour":float(spearmanr(st,ct).statistic)})
    ids=ids_by_key.reindex(s.key).to_numpy(str)
    assert_ok(len(set(ids))==len(s),"Matched identity collision")
    g=s.genus.to_numpy(str)
    zcount=np.column_stack([np.asarray(M[zone==z].sum(axis=0)).ravel() for z in range(6)])
    transfer=[]
    # Fixed phylogenetic smoothing: non-congeneric training donors only;
    # exponential decay over patristic path length (50 tree time units).
    # No outcome tuning. Genus counts then update the prior, weight 5.
    for z in range(6):
        cell=eligible[zone[eligible]==z]; test=zcount[:,z]>0
        if not len(cell):continue
        train=guard_masks(test,ids,parent_ids[z])["parent_identity"]
        if not train.any():continue
        assert_ok(A[cell][:,train].nnz==0,"Target leakage")
        t=np.flatnonzero(train);u=np.flatnonzero(test)
        W=np.exp(-D[np.ix_(u,t)]/50.)*(g[u,None]!=g[t][None,:])
        for name,y in Y.items():
            global_p=(y[t].sum(axis=0)+.5)/(len(t)+2)
            phy=(W@y[t]+5*global_p)/(W.sum(axis=1)[:,None]+5)
            gp=np.tile(global_p,(len(s),1));pp=gp.copy();hp=gp.copy()
            pp[u]=phy;hp[u]=phy
            for genus in np.unique(g[u]):
                tr=t[g[t]==genus];te=u[g[u]==genus]
                gp[te]=(y[tr].sum(axis=0)+5*global_p)/(len(tr)+5)
                hp[te]=(y[tr].sum(axis=0)+5*pp[te])/(len(tr)+5)
            obs=A[cell]@y
            losses=[float(((obs-(A[cell]@pr))**2).mean()) for pr in (np.tile(global_p,(len(s),1)),gp,pp,hp)]
            transfer.append({"cohort":tag,"zone":z,"label_source":name,"cells":len(cell),"train":len(t),"test":len(u),
              **dict(zip(("global_mse","genus_mse","phylo_mse","genus_phylo_mse"),losses))})
    return {"cohort":tag,"tree_keys":len(s),"tree_incidences":M.nnz,"eligible_cells":len(eligible),"active_branches":len(w)},turns,transfer
def main():
    a=argparse.ArgumentParser();a.add_argument("--source",type=Path,required=True);a.add_argument("--out",type=Path,required=True);a=a.parse_args()
    assert_ok(digest(a.source/"BHL.csv.gz")==BHL_SHA,"BHL source digest")
    e=pd.read_csv(a.source/"BHL.csv.gz",dtype=str,keep_default_na=False)
    assert_ok(len(e)==27095 and e.source_provider.eq("nhm_adept_bhl_2026").all(),"BHL source gate")
    e=e.loc[e.trait_name.eq("flower_primary_color")];assert_ok(len(e)==21712,"BHL colour rows")
    sp,p,coords,parent_n=source_data(a.source)
    tips,edges=read_tree(a.source)
    nm,_,_=get_wcvp_source(a.source/"WCVP")
    ids=match_gbif_to_wcvp(sp,nm).set_index("key").wcvp_accepted_plant_name_id
    par=p.merge(coords,on=["grid_x","grid_y"],validate="many_to_one")
    par["id"]=par.specieskey.map(ids)
    assert_ok(par.id.notna().all(),"Missing parent IDs")
    parent_ids={z:set(par.loc[par.zone.eq(z),"id"]) for z in range(6)}
    meta=[];families=[];summary=[];turns=[];transfer=[]
    for tag,fields,expected in [("explicit_perianth",{"petal","corolla"},1129),("generic_flower",{"petal","corolla","flower"},1732)]:
        ext,_=external_sets(e,fields)
        s=sp.loc[~sp.species.duplicated(keep=False)].copy();s["photo"]=s.source_hue9.map(PHOTO)
        s=s.merge(ext,on="species",validate="one_to_one")
        s=s.loc[s.external_status.eq("single")&s.photo.notna()&s.key.isin(set(p.specieskey))]
        assert_ok(len(s)==expected,"Matched reference drift")
        s=s.merge(tips[["tip","binomial","family"]],left_on="species",right_on="binomial",validate="one_to_one").sort_values("key").reset_index(drop=True)
        assert_ok(len(s)>=20,"Insufficient exact tips")
        P,w,D=paths_for(s.tip.to_numpy(),edges)
        f,m=memory(s,D,tag);g,t,r=geographic(s,p,coords,parent_n,P,w,D,ids,parent_ids,tag)
        g["parent_matched_keys"]=expected;g["tree_families"]=int(s.family.nunique())
        meta.append(g);families.extend(f);summary.extend(m);turns.extend(t);transfer.extend(r)
        print("COHORT",tag,json.dumps(g),flush=True)
    pool=[]
    for g in meta:
        for name in ("photo","external"):
            rr=[r for r in transfer if r["cohort"]==g["cohort"] and r["label_source"]==name]
            if not rr:continue
            n=sum(r["cells"] for r in rr)
            d={k:sum(r[k]*r["cells"] for r in rr)/n for k in ("global_mse","genus_mse","phylo_mse","genus_phylo_mse")}
            pool.append({"cohort":g["cohort"],"label_source":name,"cells":n,**d,
             "genus_gain":1-d["genus_mse"]/d["global_mse"],"phylo_gain":1-d["phylo_mse"]/d["global_mse"],
             "phylo_increment_over_genus":1-d["genus_phylo_mse"]/d["genus_mse"]})
    a.out.mkdir(parents=True,exist_ok=False)
    for name,rows in [("families",families),("memory",summary),("geographic",turns),("sector_transfer",transfer),("pooled_transfer",pool)]:
        pd.DataFrame(rows).to_csv(a.out/f"{name}.csv",index=False)
    r={"status":"COMPLETE_CROSSREPO_PHYLO","tree_source":"jinyizju/V.PhyloMaker2@7af3fb5152f691af2e4ec9d5e2e467d1b50505e9 GBOTB.extended.TPL","native_tip_only":True,"family_min_tips":20,"permutations":B,"seed":SEED,
        "cohorts":meta,"memory":summary,"family_results":families,"geographic":turns,"pooled_transfer":pool,
        "files_sha256":{f.name:digest(f) for f in sorted(a.out.glob("*.csv"))}}
    (a.out/"receipt.json").write_text(json.dumps(r,indent=2,allow_nan=False,default=int)+"\n")
    print("MOIS_CROSSREPO_PHYLO_RESULT",json.dumps(r,allow_nan=False,default=int),flush=True)
if __name__=="__main__":main()
