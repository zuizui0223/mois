#!/usr/bin/env python3
"""Fixed-tip nested visible-colour resolution bridge: CHUN x turnover x MOIS.

Photo: 2 -> 4 -> 8 categories; BHL: 2 -> 4 only. All resolutions use
identical species, memberships and pairs; no invented fine botanical labels.
Primary family support: >=20 tips and >=10 same/different pairs at each
of the five marginal representations. Conditional refinements have their
own paired support and preserve the parent-state assignment exactly.
Retrospective exploratory null diagnostics, not evolutionary rates.
"""
import argparse, json, math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata
from scripts.analysis.mois_crossrepo_phylogenetic_memory_20261209 import (
    read_tree, paths_for, BHL_SHA, PALETTE, PHOTO, source_data,
    external_sets, digest, assert_ok,
)
B=999
SEED=20261209
FINE=("white","yellow","orange","red","pink","magenta","purple","blue")
REPS=("photo2","photo4","photo8","external2","external4")
REFS=(("photo2","photo4"),("photo4","photo8"),("external2","external4"))
PRIOR=Path("results/source_receipts/mois_crossrepo_phylogenetic_memory_20261209_log_receipt.json")
def labels(s):
    y={"photo8":np.array([FINE.index(v) for v in s.source_hue9]),
       "photo4":np.array([PALETTE.index(v) for v in s.photo]),
       "external4":np.array([PALETTE.index(v) for v in s.external])}
    y["photo2"]=(y["photo4"]!=0).astype(int)
    y["external2"]=(y["external4"]!=0).astype(int)
    assert_ok(np.array_equal(y["photo4"],np.array([PALETTE.index(PHOTO[FINE[i]]) for i in y["photo8"]])),"Photo hierarchy")
    return y
def groups(keys):
    return [np.flatnonzero(keys==k) for k in np.unique(keys)]
def perm_indices(n,gs,rng):
    a=np.tile(np.arange(n),(B,1))
    for g in gs:
        for b in range(B):a[b,g]=rng.permutation(g)
    return a
def mobility(y,gs):
    return sum(len(g) for g in gs if len(np.unique(y[g]))>1)
def stats(y,i,j,rank,perms=None):
    d=y[i]!=y[j];n1=int(d.sum());n0=len(d)-n1
    assert_ok(n0>=10 and n1>=10,"Pair state support")
    centered=rank-rank.mean(); norm=np.linalg.norm(centered)
    assert_ok(norm>0,"Constant rank")
    # AUC: probability a mismatching pair is farther than a matching pair,
    # half weight for ties. Correlation of ranks with binary mismatch.
    def calc(v):
        return (v@rank - n1*(n1+1)/2)/(n0*n1), (v@centered)/(norm*np.sqrt(n0*n1/(n0+n1)))
    auc,rho=calc(d.astype(float))
    if perms is None:return float(auc),float(rho),n0,n1
    d=(y[perms[:,i]]!=y[perms[:,j]]).astype(float)
    # Only legal within-group shuffles can be used on a restricted pair set.
    assert_ok((d.sum(axis=1)==n1).all(),"Pair count changed under shuffle")
    return calc(d)
def eligible(y,i,j):
    n=int((y[i]!=y[j]).sum())
    return n>=10 and len(i)-n>=10
def summarize(records,draws,tag,kind):
    out=[]
    for name in sorted(set(x["comparison"] for x in records)):
        a=[x for x in records if x["comparison"]==name]
        if not a:continue
        d=draws[name]
        f=np.array(d["family"])
        g=np.array(d["genus"])
        obs=float(np.mean([x["auc"] for x in a]))
        fr=f.mean(axis=0);gr=g.mean(axis=0)
        r={"cohort":tag,"kind":kind,"comparison":name,"families":len(a),
           "tips":sum(x["tips"] for x in a),"pairs":sum(x["pairs"] for x in a),
           "mean_auc":obs,"mean_rho":float(np.mean([x["rho"] for x in a])),
           "family_null_auc":float(fr.mean()),"family_excess":obs-float(fr.mean()),
           "family_p_upper":float((1+(fr>=obs).sum())/(B+1)),
           "genus_null_auc":float(gr.mean()),"genus_excess":obs-float(gr.mean()),
           "genus_p_upper":float((1+(gr>=obs).sum())/(B+1)),
           "family_mobile_keys":sum(x["family_mobile_keys"] for x in a),
           "genus_mobile_keys":sum(x["genus_mobile_keys"] for x in a),
           "positive_families":sum(x["auc"]>.5 for x in a)}
        out.append(r)
    # Holm across fixed comparisons in the specific cohort and null family.
    for key in ("family_p_upper","genus_p_upper"):
        order=sorted(range(len(out)),key=lambda i:out[i][key]);prev=0.
        for j,i in enumerate(order):
            prev=max(prev,min(1.,out[i][key]*(len(out)-j)))
            out[i][key+"_holm"]=prev
    return out
def family_analysis(s,D,y,tag):
    rng=np.random.default_rng(SEED)
    fams=[];cond=[];margdraw={r:{"family":[],"genus":[]} for r in REPS}
    conddraw={a+"->"+b:{"family":[],"genus":[]} for a,b in REFS}
    core=[]
    for fam in sorted(s.family.unique()):
        idx=np.flatnonzero(s.family.to_numpy()==fam); n=len(idx)
        if n<20:continue
        i,j=np.triu_indices(n,1); ds=D[np.ix_(idx,idx)][i,j]
        if np.ptp(ds)==0:continue
        lab={k:v[idx] for k,v in y.items()}
        if not all(eligible(lab[k],i,j) for k in REPS):continue
        core.append(fam)
        rank=rankdata(ds)
        gg=groups(s.genus.to_numpy()[idx])
        fg=[np.arange(n)]
        perms=perm_indices(n,fg,rng); gp=perm_indices(n,gg,rng)
        for k in REPS:
            z=lab[k];auc,rho,n0,n1=stats(z,i,j,rank)
            na,_=stats(z,i,j,rank,perms); ng,_=stats(z,i,j,rank,gp)
            margdraw[k]["family"].append(na);margdraw[k]["genus"].append(ng)
            fams.append({"cohort":tag,"family":fam,"comparison":k,"tips":n,"pairs":len(i),
                "same_pairs":n0,"different_pairs":n1,"states":len(set(z)),
                "auc":auc,"rho":rho,"family_null_auc":float(na.mean()),"genus_null_auc":float(ng.mean()),
                "family_mobile_keys":mobility(z,fg),"genus_mobile_keys":mobility(z,gg)})
        for a,b in REFS:
            parent,child=lab[a],lab[b]
            ok=parent[i]==parent[j];ii=i[ok];jj=j[ok]
            if len(ii)<20 or not eligible(child,ii,jj) or np.ptp(ds[ok])==0:continue
            rr=rankdata(ds[ok])
            pg=groups(parent)
            g=s.genus.to_numpy()[idx]
            pgg=groups(np.array([str(x)+"|"+str(v) for x,v in zip(g,parent)]))
            perm=perm_indices(n,pg,rng); gen=perm_indices(n,pgg,rng)
            name=a+"->"+b
            auc,rho,n0,n1=stats(child,ii,jj,rr)
            na,_=stats(child,ii,jj,rr,perm);ng,_=stats(child,ii,jj,rr,gen)
            conddraw[name]["family"].append(na);conddraw[name]["genus"].append(ng)
            cond.append({"cohort":tag,"family":fam,"comparison":name,"tips":n,"pairs":len(ii),
                "same_pairs":n0,"different_pairs":n1,"states":len(set(child)),
                "auc":auc,"rho":rho,"family_null_auc":float(na.mean()),"genus_null_auc":float(ng.mean()),
                "family_mobile_keys":mobility(child,pg),"genus_mobile_keys":mobility(child,pgg)})
    assert_ok(len(core)>0,"No common family support")
    # For resolution changes report family-paired differences and a joint
    # fixed-count randomization diagnostic; not a test of equality of effects.
    diff=[]
    for a,b in REFS:
        aa={r["family"]:r["auc"] for r in fams if r["comparison"]==a}
        bb={r["family"]:r["auc"] for r in fams if r["comparison"]==b}
        delta=np.array([bb[k]-aa[k] for k in core])
        sims=np.array(margdraw[b]["family"])-np.array(margdraw[a]["family"])
        null=sims.mean(axis=0)
        diff.append({"cohort":tag,"comparison":a+"->"+b,"families":len(core),
            "mean_auc_change":float(delta.mean()),"families_increase":int((delta>0).sum()),
            "families_decrease":int((delta<0).sum()),"null_mean":float(null.mean()),
            "null_central_range":[float(x) for x in np.quantile(null,[.025,.975])]})
    return fams,cond,summarize(fams,margdraw,tag,"marginal"),summarize(cond,conddraw,tag,"conditional"),diff,core
def expectation(D,Y,groups):
    codes=pd.factorize(groups,sort=True)[0]
    G=sparse.csr_matrix((np.ones(len(codes)),(np.arange(len(codes)),codes)),shape=(len(codes),int(codes.max())+1))
    N=np.asarray(G.sum(axis=0)).ravel();prob=(G.T@Y)/N[:,None]
    W=D@G
    v=np.divide(N*(1-(prob**2).sum(axis=1)),N-1,out=np.zeros_like(N),where=N>1)
    mu=W@prob
    return np.asarray((mu**2).sum(axis=1)+D.power(2)@(G@v)-W.power(2)@(v/N)).ravel()
def geography(s,p,coords,parent_n,y,tag,prior):
    q=p.loc[p.specieskey.isin(s.key)]
    ix=pd.MultiIndex.from_frame(coords[["grid_x","grid_y"]])
    ii=ix.get_indexer(pd.MultiIndex.from_frame(q[["grid_x","grid_y"]]))
    jj=pd.Index(s.key).get_indexer(q.specieskey)
    assert_ok((ii>=0).all() and (jj>=0).all(),"Missing indices")
    M=sparse.csr_matrix((np.ones(len(q)),(ii,jj)),shape=(len(coords),len(s)))
    assert_ok(M.nnz==len(q),"Duplicates")
    n=np.asarray(M.sum(axis=1)).ravel()
    elig=np.flatnonzero((n>=20)&(parent_n.reindex(ix,fill_value=0).to_numpy()>=100))
    A=(sparse.diags(1/np.maximum(n,1))@M).tocsr()
    zone=coords.zone.to_numpy(int);xy=coords[["grid_x","grid_y"]].to_numpy(int);loc={tuple(xy[i]):int(i) for i in elig}
    lags=[1,2,5,10,20];edges={l:[] for l in lags};anchors=[]
    for i in elig:
        for axis in (0,1):
            js=[loc.get((xy[i,0]+(l if axis==0 else 0),xy[i,1]+(l if axis==1 else 0))) for l in lags]
            js=[j if j is not None and zone[j]==zone[i] else None for j in js]
            for l,j in zip(lags,js):
                if j is not None:edges[l].append((i,j))
            if all(j is not None for j in js):anchors.append((i,js))
    assert_ok(len(anchors)>0,"No common anchors")
    assert_ok(M.nnz==prior["tree_incidences"] and len(elig)==prior["eligible_cells"],"Prior support replay")
    K={"photo2":2,"photo4":4,"photo8":8,"external2":2,"external4":4}
    Ys={k:np.eye(K[k])[v] for k,v in y.items()};g=s.genus.to_numpy(str)
    par={"photo4":"photo2","photo8":"photo4","external4":"external2"}
    rows=[];errors=[]
    for support in ("all_pairs","common_anchors"):
        for k,l in enumerate(lags):
            e=np.array(edges[l] if support=="all_pairs" else [(i,js[k]) for i,js in anchors],int)
            D=(A[e[:,0]]-A[e[:,1]]).tocsr()
            T=np.asarray(D.power(2).sum(axis=1)).ravel();st=np.asarray(abs(D).sum(axis=1)).ravel()/2
            tv={}
            for name in REPS:
                Y=Ys[name];C=D@Y
                V=np.abs(C).sum(axis=1)/2;tv[name]=V
                Q=(C**2).sum(axis=1)
                glob=expectation(D,Y,np.zeros(len(s),int));gen=expectation(D,Y,g)
                # Parent-conditioned fine-label null preserves the observed
                # coarse geographic distribution and global child counts.
                Eparent=None;Egp=None
                if name in par:
                    a=y[par[name]]
                    Eparent=expectation(D,Y,a)
                    Egp=expectation(D,Y,np.array([str(x)+"|"+str(v) for x,v in zip(g,a)]))
                row={"cohort":tag,"support":support,"lag_km":100*l,"comparison":name,"pairs":len(e),
                     "species_tv":float(st.mean()),"colour_tv":float(V.mean()),"Q":float(Q.mean()),
                     "Q_over_T":float(Q.sum()/T.sum()),"global_expected_Q":float(glob.mean()),
                     "genus_expected_Q":float(gen.mean()),
                     "Q_over_global":float(Q.sum()/glob.sum()),
                     "parent_expected_Q":None if Eparent is None else float(Eparent.mean()),
                     "genus_parent_expected_Q":None if Egp is None else float(Egp.mean())}
                if name in par:
                    # exact signed expected excess under nested null
                    row["parent_excess_Q"]=float((Q-Eparent).mean())
                    row["genus_parent_excess_Q"]=float((Q-Egp).mean())
                rows.append(row)
            assert_ok(np.all(tv["photo2"]<=tv["photo4"]+1e-12) and np.all(tv["photo4"]<=tv["photo8"]+1e-12)
                    and np.all(tv["external2"]<=tv["external4"]+1e-12),"Nested TV violated")
            if support=="all_pairs":
                for source in ("photo","external"):
                    old=next(z for z in prior["geographic"] if z["label_source"]==source and z["lag_km"]==100*l)
                    err=abs(tv[source+"4"].mean()-old["colour_TV"]);assert_ok(err<1e-11,"Prior broad4 TV drift");errors.append(float(err))
    growth=[]
    for support in ("all_pairs","common_anchors"):
        for name in REPS:
            a,b=[next(z for z in rows if z["support"]==support and z["comparison"]==name and z["lag_km"]==l) for l in (100,2000)]
            q=b["Q"]-a["Q"];e=b["global_expected_Q"]-a["global_expected_Q"]
            growth.append({"cohort":tag,"support":support,"comparison":name,"growth_Q":q,"growth_global":e,
                           "growth_over_global":q/e if abs(e)>1e-12 else None,
                           "growth_genus_residual":q-(b["genus_expected_Q"]-a["genus_expected_Q"]),
                           "growth_parent_residual":None if name not in par else q-(b["parent_expected_Q"]-a["parent_expected_Q"]),
                           "growth_genus_parent_residual":None if name not in par else q-(b["genus_parent_expected_Q"]-a["genus_parent_expected_Q"]),
                           "TV100":a["colour_tv"],"TV2000":b["colour_tv"]})
    return rows,growth,{"tree_keys":len(s),"tree_incidences":M.nnz,"eligible_cells":len(elig),"anchors":len(anchors),
                        "replay_values":len(errors),"max_replay_error":max(errors)}
def main():
    a=argparse.ArgumentParser();a.add_argument("--source",type=Path,required=True);a.add_argument("--out",type=Path,required=True);a=a.parse_args()
    old=json.loads(PRIOR.read_text())["result"]
    assert_ok(old["status"]=="COMPLETE_CROSSREPO_PHYLO","Prior receipt")
    assert_ok(digest(a.source/"BHL.csv.gz")==BHL_SHA,"BHL hash")
    e=pd.read_csv(a.source/"BHL.csv.gz",dtype=str,keep_default_na=False)
    assert_ok(len(e)==27095 and e.source_provider.eq("nhm_adept_bhl_2026").all(),"BHL source")
    e=e.loc[e.trait_name.eq("flower_primary_color")];assert_ok(len(e)==21712,"BHL rows")
    sp,p,coords,parent_n=source_data(a.source);tips,ed=read_tree(a.source)
    fams=[];conds=[];sums=[];diffs=[];geo=[];growth=[];metas=[]
    for tag,fields,expected in [("explicit_perianth",{"petal","corolla"},732),("generic_flower",{"petal","corolla","flower"},1149)]:
        ext,_=external_sets(e,fields);s=sp.loc[~sp.species.duplicated(keep=False)].copy()
        s["photo"]=s.source_hue9.map(PHOTO);s=s.merge(ext,on="species",validate="one_to_one")
        s=s.loc[s.external_status.eq("single")&s.photo.notna()&s.key.isin(set(p.specieskey))]
        s=s.merge(tips[["tip","binomial","family"]],left_on="species",right_on="binomial",validate="one_to_one").sort_values("key").reset_index(drop=True)
        assert_ok(len(s)==expected,"Tip frame drift")
        P,w,D=paths_for(s.tip.to_numpy(),ed);y=labels(s)
        f,c,m,cm,d,core=family_analysis(s,D,y,tag)
        prior=next(x.copy() for x in old["cohorts"] if x["cohort"]==tag)
        prior["geographic"]=[x for x in old["geographic"] if x["cohort"]==tag]
        g,gr,meta=geography(s,p,coords,parent_n,y,tag,prior)
        meta.update({"cohort":tag,"common_families":core,"common_family_tips":sum(x["tips"] for x in f if x["comparison"]=="photo2"),
                     "class_counts":{k:np.bincount(v,minlength={"photo2":2,"photo4":4,"photo8":8,"external2":2,"external4":4}[k]).tolist() for k,v in y.items()}})
        fams.extend(f);conds.extend(c);sums.extend(m+cm);diffs.extend(d);geo.extend(g);growth.extend(gr);metas.append(meta)
        print("COHORT",tag,json.dumps(meta),flush=True)
    a.out.mkdir(parents=True,exist_ok=False)
    for name,rows in [("family_marginal",fams),("family_conditional",conds),("memory_summary",sums),("resolution_changes",diffs),("geography",geo),("growth",growth)]:
        pd.DataFrame(rows).to_csv(a.out/f"{name}.csv",index=False)
    report={"status":"COMPLETE_NESTED_COLOUR_RESOLUTION","cohorts":metas,
        "marginal_and_conditional_memory":sums,"resolution_changes":diffs,"geographic":geo,"growth":growth,
        "permutations":B,"seed":SEED,"family_min_tips":20,"min_each_pair_state":10,
        "photo_resolutions":[2,4,8],"text_resolutions":[2,4],
        "source_labels_changed":False,"molecular_data_joined":False,
        "output_sha256":{f.name:digest(f) for f in sorted(a.out.glob("*.csv"))}}
    (a.out/"receipt.json").write_text(json.dumps(report,indent=2,allow_nan=False,default=int)+"\n")
    print("MOIS_NESTED_RESOLUTION_RESULT",json.dumps(report,allow_nan=False,default=int),flush=True)
if __name__=="__main__":main()
