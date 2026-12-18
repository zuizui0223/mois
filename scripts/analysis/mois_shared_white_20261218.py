"""Run with paired-grid.zip, GEO.zip, ECOLOGY.zip and the two archived slope CSVs."""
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
for src,digest in [("bhl","3099cba9980efbfaa83e141a2d599adbef09567445db477032bde0a66f84cb5b"),
                   ("baseflor","c09a690ffc4b84a114d27d8c5d9e44169bce29f38363a2aff9fbce5e8faf43cb")]:
    assert hashlib.sha256(Path(src+"_slopes.csv").read_bytes()).hexdigest()==digest
rows=[]
z=ZipFile("paired-grid.zip")
for name in ["explicit_perianth","include_generic_flower","baseflor_north"]:
    base=name=="baseflor_north"
    old=pd.read_csv("baseflor_slopes.csv" if base else "bhl_slopes.csv")
    d=np.load(io.BytesIO(z.read(name+".npz")),allow_pickle=False)
    c=pd.DataFrame(d["grid"],columns=keys+["zone"]).merge(e,on=keys,how="left",validate="1:1").merge(g,on=keys,how="left",validate="1:1")
    assert np.array_equal(c[keys].values,d["grid"][:,:2])
    n=d["n"]
    x=np.column_stack([np.log1p(c.present_precip_mm),c.present_temperature_C,c.sampled_land_median_elevation_m,np.log1p(n)])
    for threshold in ([20] if base else [20,50]):
        tag=f"{name}_{threshold}"
        i=np.flatnonzero(np.isfinite(x).all(axis=1)&(n>=threshold))
        sd=x[i].std(axis=0)
        X=(x[i]-x[i].mean(axis=0))/sd
        for spec in ["within500","within1000","pooled"]:
            keep,Z,P,fe,cl,ng,df=design(c.iloc[i].reset_index(drop=True),X,spec)
            ix=i[keep]
            Y=d["outcomes"][ix]
            beta,se,lo,hi=regression(Y,Z,P,fe,cl,ng,df)
            a=old[(old.cohort==tag)&(old.spec==spec)&(old.component=="total")&(old.hue=="white")].set_index("source").loc[["photo","external"]]
            assert np.allclose(a[["beta","cluster_se","low","high"]].values,np.array([beta,se,lo,hi])[:,:2].T,atol=1e-9,rtol=0),tag
            assert max(abs(beta[0]-beta[1]-beta[2]),abs(beta[5]+beta[3]-beta[0]),abs(beta[3]-beta[4]-beta[2]),abs(beta[6:9].sum()-beta[2]))<1e-9
            w=P[0] if fe is None else demean(P[0,:,None],fe).ravel()
            null=(100*w/n[ix])@d["null_counts"][ix]-beta[6]-beta[7]
            assert len(null)==999
            pperm=(1+np.sum(abs(null)>=abs(beta[8])-1e-12))/1000
            p=2*t.sf(abs(beta[2])/se[2],ng-1)
            rows.append(dict(cohort=tag,spec=spec,cells=len(ix),clusters=ng,photo=beta[0],external=beta[1],difference=beta[2],low=lo[2],high=hi[2],photo_only=beta[3],external_only=beta[4],both=beta[5],both_p=2*t.sf(abs(beta[5])/se[5],ng-1),both_lo=lo[5],both_hi=hi[5],genus=beta[6],range_region=beta[7],residual=beta[8],p=p,perm=pperm,rain_sd=sd[0]))
out=pd.DataFrame(rows)
assert len(out)==15 and not out.isna().any().any()
for key in ["p","perm","both_p"]:
    out[key+"_holm"]=holm(out[key])
ref=pd.read_csv("white_contrast_20261218.csv")
pd.testing.assert_frame_equal(out[ref.columns],ref,rtol=1e-10,atol=1e-10)
assert (out.both>0).all() and (out.both_p_holm<.05).sum()==14
out.to_csv("white_shared_20261218.csv",index=False)
print(out.round(4).to_string(index=False))
