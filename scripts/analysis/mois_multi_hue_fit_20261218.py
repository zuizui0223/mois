"""Run with multi-hue.zip, GEO.zip, ECOLOGY.zip and white_support_results.csv."""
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
z=ZipFile("multi-hue.zip")
ref=pd.read_csv("white_support_results.csv")
hues=["white","yellow_orange","red_pink","blue_purple"]
for name in ["explicit_perianth","generic","baseflor"]:
    d=np.load(io.BytesIO(z.read(name+".npz")),allow_pickle=False)
    c=pd.DataFrame(d["grid"],columns=keys+["zone"]).merge(e,on=keys,how="left",validate="1:1").merge(g,on=keys,how="left",validate="1:1")
    assert np.array_equal(c[keys].values,d["grid"][:,:2])
    n=d["n"]
    x=np.column_stack([np.log1p(c.present_precip_mm),c.present_temperature_C,c.sampled_land_median_elevation_m,np.log1p(n)])
    A=d["counts"]
    G=d["genus"]
    print(name,d["size"],d["totals"])
    for threshold in [20,50]:
        eligible=np.isfinite(x).all(axis=1)&(n>=threshold)
        X=(x-x[eligible].mean(axis=0))/x[eligible].std(axis=0)
        for cutoff in [0,1,5]:
            i=np.flatnonzero(eligible&(A[:,:4].min(axis=1)>=cutoff))
            for spec in ["within500","within1000","pooled"]:
                try:keep,Z,P,fe,cl,ng,df=design(c.iloc[i].reset_index(drop=True),X[i],spec)
                except ValueError as err:
                    if len(i)<100 or str(err)=="Insufficient or singular design":continue
                    raise
                ix=i[keep]
                if cutoff==0:
                    if name!="explicit_perianth":continue
                    assert (A[ix,0]>0).all()
                    Y={"white":100*A[ix,4]/A[ix,0]}
                else:
                    R=100*A[ix,4:8]/A[ix,:4]
                    B=100*G[ix,4:8]/G[ix,:4]
                    Y=dict(zip(hues,R.T))
                    for j,h in enumerate(hues):
                        Y["resid_"+h]=R[:,j]-B[:,j]
                        Y["any_"+h]=100*A[ix,j]/n[ix]
                        Y["alone_"+h]=100*(A[ix,j]-A[ix,j+4])/n[ix]
                        Y["population_"+h]=100*A[ix,j+4]/n[ix]
                        if j:Y["white_minus_"+h]=R[:,0]-R[:,j]
                    Y["all"]=100*A[ix,8]/n[ix]
                    Y["nonwhite_multiple_all"]=100*A[ix,9]/n[ix]
                beta,se,lo,hi=regression(np.column_stack(list(Y.values())),Z,P,fe,cl,ng,df)
                if cutoff==0:
                    v=ref[(ref.cohort=="expanded_perianth_"+str(threshold))&(ref.spec==spec)&(ref.label=="single_share")].iloc[0]
                    assert np.allclose([beta[0],lo[0],hi[0]],[-v.beta,-v.high,-v.low],atol=1e-9,rtol=0)
                for j,h in enumerate(Y):
                    family="hue" if h in hues else h.split("_")[0]
                    rows.append(dict(source=name,threshold=threshold,min_per_hue=cutoff,spec=spec,cells=len(ix),clusters=ng,metric=h,family=family,beta=beta[j],low=lo[j],high=hi[j],p=2*t.sf(abs(beta[j])/se[j],ng-1) if se[j]>0 else 1))
out=pd.DataFrame(rows)
out["adj"]=out.groupby(["source","threshold","min_per_hue","spec","family"]).p.transform(holm)
out["across_designs"]=out.groupby(["source","min_per_hue","family"]).p.transform(holm)
assert len(out.query("min_per_hue==0"))==6
out.to_csv("multi_hue.csv",index=False)
print(out.query("min_per_hue==1 and threshold==20 and spec=='within500' and source=='explicit_perianth'").round(4).to_string(index=False))
