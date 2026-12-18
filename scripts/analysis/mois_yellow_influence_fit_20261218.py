"""Use yellow-influence.zip, GEO.zip, ECOLOGY.zip and mois_yellow_tree_20261218.csv."""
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
z=ZipFile("yellow-influence.zip")
d=np.load(io.BytesIO(z.read("influence.npz")),allow_pickle=False)
ref=pd.read_csv("mois_yellow_tree_20261218.csv")
c=pd.DataFrame(d["grid"],columns=keys+["zone"]).merge(e,on=keys,how="left",validate="1:1").merge(g,on=keys,how="left",validate="1:1")
assert np.array_equal(c[keys].values,d["grid"][:,:2])
n=d["n"]
x=np.column_stack([np.log1p(c.present_precip_mm),c.present_temperature_C,c.sampled_land_median_elevation_m,np.log1p(n)])

A=d["counts"]

Y=A[:,1]
R=d["genusYR"].sum(1)
assert np.array_equal(R,d["familyYR"].sum(1))
for level in ["genus","family"]:
    names=d[level]
    vals={k:d[level+k] for k in ["N","W","Y","R","B","YR","single"]}
    assert np.array_equal(vals["Y"].sum(1),Y)
    candidates=np.where(d[level+"Ykeys"]>0)[0]
    for threshold in [20,50]:
        eligible=np.isfinite(x).all(axis=1)&(n>=threshold)
        X=(x-x[eligible].mean(axis=0))/x[eligible].std(axis=0)
        for cutoff in [1,5]:
            for spec in ["within500","within1000","pooled"]:
                primary=threshold==20 and cutoff==1 and spec=="within500"
                i=np.flatnonzero(eligible&(A.min(axis=1)>=cutoff))
                keep,Z,P,fe,cl,ng,df=design(c.iloc[i].reset_index(drop=True),X[i],spec)
                ix=i[keep]
                w=P[0] if fe is None else demean(P[0,:,None],fe).ravel()
                base=w@(100*R[ix]/Y[ix])
                expected=ref.query("threshold==@threshold and cutoff==@cutoff and spec==@spec and tree==False and metric=='YR'").iloc[0]
                assert abs(base-expected.beta)<1e-9
                contrib=(100*w/Y[ix])@vals["YR"][ix]
                solo=(100*w/n[ix])@vals["single"][ix]
                assert abs(contrib.sum()-base)<1e-9
                if primary:
                    top=np.argsort(-contrib)[:5]
                    drop=np.argsort(solo)[:5]
                runs=[("one",[j]) for j in (candidates if primary else top)]
                for m in [2,3,5]:
                    runs.extend([("top"+str(m),top[:m]),("solo"+str(m),drop[:m])])
                for kind,js in runs:
                    def gone(k):return vals[k][:,js].sum(1)
                    y=Y-gone("Y")
                    r=R-gone("YR")
                    nn=n-gone("N")
                    support=np.column_stack([A[:,j]-gone(k) for j,k in enumerate("WYRB")])
                    ii=np.flatnonzero(eligible&(nn>=threshold)&(support.min(axis=1)>=cutoff))
                    XX=X[ii].copy()
                    XX[:,3]=np.log1p(nn[ii])
                    k,z1,p1,f1,cl1,ng1,df1=design(c.iloc[ii].reset_index(drop=True),XX,spec)
                    jj=ii[k]
                    beta,se,lo,hi=regression((100*r[jj]/y[jj])[:,None],z1,p1,f1,cl1,ng1,df1)
                    rows.append(dict(level=level,threshold=threshold,cutoff=cutoff,spec=spec,kind=kind,
                        removed="|".join(names[js]),keys_y=d[level+"Ykeys"][js].sum(),keys_yr=d[level+"YRkeys"][js].sum(),
                        original=base,contribution=contrib[js].sum(),solo=solo[js].sum(),fixed=base-contrib[js].sum(),
                        cells=len(jj),refit=beta[0],low=lo[0],high=hi[0],change=base-beta[0]))
out=pd.DataFrame(rows)
out.to_csv("influence.csv",index=False)
for level in ["genus","family"]:
 a=out.query("level==@level and threshold==20 and cutoff==1 and spec=='within500'")
 b=a.query("kind=='one'")
 print(level,len(b),b.refit.min(),b.refit.max(),(b.low>0).sum())
 print(pd.concat([b.nlargest(5,'contribution'),b.nlargest(3,'change'),a.query("kind!='one'")])[["kind","removed","keys_y","keys_yr","contribution","solo","cells","refit","low","high"]].round(3).to_string(index=False))
