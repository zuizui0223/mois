"""Run with yellow-tree.zip, GEO.zip, ECOLOGY.zip and mois_multi_hue_20261218.csv."""
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.stats import t
import hashlib,io

def assert_ok(ok,msg):
    if not ok: raise ValueError(msg)

def block_codes(coords, size):
    return pd.factorize(pd.MultiIndex.from_arrays(
        [coords.zone,coords.grid_x//size,coords.grid_y//size]),sort=True)[0]

def demean(x,c):
    c=np.asarray(c)
    n=np.bincount(c)
    sm=np.zeros((len(n),x.shape[1]))
    np.add.at(sm,c,x)
    return x-sm[c]/n[c,None]

def design(coords,X,spec):
    if spec=="pooled":
        keep=np.arange(len(coords)); Z=np.column_stack([X,np.ones(len(X))])
        fe=None
    else:
        k=5 if spec=="within500" else 10
        g=block_codes(coords,k); keep=np.flatnonzero(np.bincount(g)[g]>=2)
        fe=block_codes(coords.iloc[keep],k)
        Z=demean(X[keep],fe)
    cluster=block_codes(coords.iloc[keep],10)
    ng=int(cluster.max())+1
    df=len(keep)-Z.shape[1]-(int(fe.max())+1 if fe is not None else 0)
    assert_ok(len(keep)>100 and ng>=20 and df>0 and
              np.linalg.matrix_rank(Z)==Z.shape[1],"Insufficient or singular design")
    P=np.linalg.pinv(Z)
    assert_ok(np.max(abs(P@Z-np.eye(Z.shape[1])))<1e-8,"Regression operator invalid")
    return keep, Z, P, fe, cluster, ng, df

def regression(Y,Z,P,fe,cluster,ng,df):
    Q=demean(Y,fe) if fe is not None else Y
    beta=P@Q
    e=Q-Z@beta
    score=np.zeros((ng,Y.shape[1]))
    np.add.at(score,cluster,P[0,:,None]*e)
    se=np.sqrt((score**2).sum(axis=0)*ng/(ng-1)*(len(Y)-1)/df)
    critical=t.ppf(.975,ng-1)
    return beta[0],se,beta[0]-critical*se,beta[0]+critical*se

def holm(p):
    p=np.asarray(p,float)
    i=np.argsort(p,kind="stable")
    out=np.empty_like(p)
    out[i]=np.minimum(1,np.maximum.accumulate(p[i]*(len(p)-np.arange(len(p)))))
    return out


def table(file,h):
    assert_ok(hashlib.sha256(Path(file).read_bytes()).hexdigest()==h,file)
    with ZipFile(file) as z:
        name,=[x for x in z.namelist() if x.endswith(".csv.gz")]
        return pd.read_csv(z.open(name),compression="gzip")

e=table("ECOLOGY.zip","4f5d8fc3a308482fc3645d796a779d1a4725c51ed2afbf6a06e61fd6213f3ee6")
g=table("GEO.zip","cbe1eef381e3e1a0062dbf5134b047f947338b7c499d2ecc0cd22ee8855909fd")
assert len(e)==12295 and len(g)==18577
keys=["grid_x","grid_y"]
rows=[]
z=ZipFile("yellow-tree.zip")
d=np.load(io.BytesIO(z.read("yellow.npz")),allow_pickle=False)
ref=pd.read_csv("mois_multi_hue_20261218.csv")
F=pd.DataFrame(d["values"],columns=d["names"])
print(dict(zip(d["names"],d["totals"])))
c=pd.DataFrame(d["grid"],columns=keys+["zone"]).merge(e,on=keys,how="left",validate="1:1").merge(g,on=keys,how="left",validate="1:1")
assert np.array_equal(c[keys].values,d["grid"][:,:2])
n=d["n"]
x=np.column_stack([np.log1p(c.present_precip_mm),c.present_temperature_C,c.sampled_land_median_elevation_m,np.log1p(n)])

A=d["counts"]
assert np.allclose(F.iloc[:,:8].sum(axis=1),A[:,1])
labels=["Y","YW","YR","YWR","YB","YWB","YRB","YWRB"]
for threshold in [20,50]:
    eligible=np.isfinite(x).all(axis=1)&(n>=threshold)
    X=(x-x[eligible].mean(axis=0))/x[eligible].std(axis=0)
    for cutoff in [1,5]:
        for tree in [False,True]:
            i=np.flatnonzero(eligible&(A.min(axis=1)>=cutoff)&(F.tip.values>=int(tree)))
            for spec in ["within500","within1000","pooled"]:
                keep,Z,P,fe,cl,ng,df=design(c.iloc[i].reset_index(drop=True),X[i],spec)
                ix=i[keep]
                den=F.tip.values[ix] if tree else A[ix,1]
                L=F.iloc[ix,:8].to_numpy()
                Y={}
                if not tree:
                    for j,key in enumerate(labels):
                        Y[key]=100*L[:,j]/den
                        Y["all_"+key]=100*L[:,j]/n[ix]
                    Y["with_red"]=100*L[:,[2,3,6,7]].sum(1)/den
                    Y["without_red_multi"]=100*L[:,[1,4,5]].sum(1)/den
                y=100*(F.tip_multi.values[ix] if tree else L[:,1:].sum(1))/den
                Y["observed"]=y
                if tree:Y["full_same_cells"]=100*L[:,1:].sum(1)/A[ix,1]
                null={}
                w=P[0] if fe is None else demean(P[0,:,None],fe).ravel()
                for key in (["tip_family","tip_genus","tip_cut50","tip_cut80","tip_cut95"] if tree else ["genus"]):
                    Y[key]=100*F[key].values[ix]/den
                    Y["res_"+key]=y-Y[key]
                    if key+"_null" in d.files:
                        v=100*w/den
                        sim=v@d[key+"_null"][ix]-w@Y[key]
                        null["res_"+key]=(1+np.sum(abs(sim)>=abs(w@(y-Y[key]))-1e-10))/1000
                beta,se,lo,hi=regression(np.column_stack(list(Y.values())),Z,P,fe,cl,ng,df)
                if not tree:
                    q=ref.query("source=='explicit_perianth' and threshold==@threshold and min_per_hue==@cutoff and spec==@spec and metric=='yellow_orange'").iloc[0]
                    assert abs(w@y-q.beta)<1e-9 and abs(beta[2:16:2].sum()-q.beta)<1e-9
                for j,k in enumerate(Y):
                    if k in ("tip_cut50","res_tip_cut50"):continue  # one clade, no contrast
                    rows.append(dict(threshold=threshold,cutoff=cutoff,tree=tree,spec=spec,cells=len(ix),metric=k,beta=beta[j],low=lo[j],high=hi[j],p=2*t.sf(abs(beta[j])/se[j],ng-1) if se[j]>0 else 1,perm=null.get(k,np.nan)))
out=pd.DataFrame(rows)
for prefix in ["","all_"]:
    mask=out.metric.isin([prefix+h for h in labels[1:]])
    out.loc[mask,"holm7"]=out[mask].groupby(["threshold","cutoff","spec"]).p.transform(holm)
    out.loc[mask,"holm84"]=holm(out.loc[mask,"p"].values)
mask=out.perm.notna()
out.loc[mask,"perm_adj"]=holm(out.loc[mask,"perm"].values)
out.to_csv("yellow_tree.csv",index=False)
print(out.query("threshold==20 and cutoff==1 and spec=='within500'").round(4).to_string(index=False))
