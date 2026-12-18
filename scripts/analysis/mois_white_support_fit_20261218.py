"""Run with white-support.zip, GEO.zip, ECOLOGY.zip and the two archived slope CSVs."""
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
z=ZipFile("white-support.zip")
for name in ["explicit_perianth","include_generic_flower","baseflor_north","expanded_perianth"]:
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
            cols=d["colnames"].tolist()
            totals=list(d["totals"])
            if name=="expanded_perianth":
                j,k=cols.index("external"),cols.index("text_multi_white")
                Y=np.column_stack([Y,Y[:,j]+Y[:,k],Y[:,j]-Y[:,k]])
                cols.extend(["any_text_white","single_minus_multi"])
                totals.extend([totals[j]+totals[k],np.nan])
                anyw=Y[:,-2]
                if (anyw>0).all():
                    Y=np.column_stack([Y,100*Y[:,j]/anyw])
                    cols.append("single_share")
                    totals.append(np.nan)
            beta,se,lo,hi=regression(Y,Z,P,fe,cl,ng,df)
            if name!="expanded_perianth":
                a=old[(old.cohort==tag)&(old.spec==spec)&(old.component=="total")&(old.hue=="white")].set_index("source").loc[["photo","external"]]
                assert np.allclose(a[["beta","cluster_se","low","high"]].values,np.array([beta,se,lo,hi])[:,:2].T,atol=1e-9,rtol=0),tag
            for h in ("photo","both"):
                terms=[cols.index(h+suffix) for suffix in ("_single80","_multiple","_lower")]
                assert np.allclose(Y[:,terms].sum(axis=1),Y[:,cols.index(h)])
            for j,label in enumerate(cols):
                if totals[j]==0:continue
                rows.append(dict(cohort=tag,spec=spec,cells=len(ix),keys=int(d["size"]),label=label,
                    label_keys=totals[j],beta=beta[j],low=lo[j],high=hi[j],
                    p=2*t.sf(abs(beta[j])/se[j],ng-1) if se[j]>0 else 1.))
out=pd.DataFrame(rows)
out["family"]=np.where(out.cohort.str.startswith("expanded"),"expanded","matched")
out["holm"]=out.groupby(["family","label"]).p.transform(holm)
assert len(out.query("family=='matched' and label=='both_single80'"))==15
out["threshold_holm"]=np.nan
q=out.family.eq("matched") & out.label.str.fullmatch("both_single(60|70|80|90)")
assert q.sum()==60
out.loc[q,"threshold_holm"]=holm(out.loc[q,"p"].values)
out.to_csv("white_support_results.csv",index=False)
print(out.query("spec=='within500' and cohort in ['explicit_perianth_20','baseflor_north_20','expanded_perianth_20']").round(4).to_string(index=False))
