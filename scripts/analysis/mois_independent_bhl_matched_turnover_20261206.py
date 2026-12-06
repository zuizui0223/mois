#!/usr/bin/env python3
"""Independent botanical-text replication on identical recorded native memberships.

NHM ADEPT/BHL evidence is an independently sourced NLP trait proxy, not an
independently annotated flower image. No changes to the original catalogue.
Primary: exact-name, explicit petal/corolla, single broad class across all
parseable relevant records, rejecting unknown or out-of-palette tokens.
Sensitivity adds generic flower-colour fields; never uses labellum alone.
"""
from __future__ import annotations
import argparse, hashlib, json, re
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy import sparse
from scripts.analysis.mois_global_hue9_community_assembly_genus_null_20261118 import signed_original
from scripts.analysis.mois_wcvp_native_hue9_geographical_null_20261118 import (
    assign_cells_broad_region, get_wcvp_source, match_gbif_to_wcvp,
)
from scripts.analysis.mois_global_hue9_regional_pool_conditional_null_20261121 import geographic_regions

BHL_SHA = "e392e51671a11438f054d332616a81741bccd6e61c6b000790efef264d36f39a"
PALETTE = ("white", "yellow_orange", "red_pink", "blue_purple")
PHOTO = {"white":"white", "yellow":"yellow_orange", "orange":"yellow_orange",
         "red":"red_pink", "pink":"red_pink", "magenta":"red_pink",
         "purple":"blue_purple", "blue":"blue_purple"}
WORDS = {
 "white":"white whitish cream creamy ivory",
 "yellow_orange":"yellow yellowish orange orangish golden gold straw stramineous ochre",
 "red_pink":"red reddish pink pinkish rose roseate maroon scarlet crimson magenta fuchsia peach cherry coral",
 "blue_purple":"blue bluish azure purple purplish violet violaceous lilac mauve mauvish lavender plum",
}
TOKEN = {v:k for k, vv in WORDS.items() for v in vv.split()}
FIELD = re.compile(r"(?:^|;\s*)(flower|petal|corolla|labellum) colour:\s*([^;]*)", re.I)
BINOMIAL = re.compile(r"^[A-Z][A-Za-z-]+ [a-z][A-Za-z-]+$")

def assert_ok(ok, message):
    if not bool(ok):
        raise ValueError(message)

def digest(p):
    with open(p,"rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def parse_value(v):
    # Deliberately reject unrecognized terms, including green/brown/black and
    # compound/qualified words, rather than treating them as nonwhite.
    terms = [t.strip().lower() for t in v.split(",")]
    if not terms or any(t not in TOKEN for t in terms):
        return None
    return {TOKEN[t] for t in terms}

def external_sets(evidence, fields):
    values = defaultdict(set)
    unresolved = set()
    rows, unknown = 0, 0
    for rec in evidence.itertuples(index=False):
        name = rec.accepted_species
        if not BINOMIAL.fullmatch(name):
            continue
        found = [(kind.lower(), val) for kind,val in FIELD.findall(rec.source_excerpt)
                 if kind.lower() in fields]
        if not found:
            continue
        rows += 1
        for _, val in found:
            x = parse_value(val)
            if x is None:
                unresolved.add(name)
                unknown += 1
            else:
                values[name].update(x)
    names = set(values) | unresolved
    status = {s: ("unresolved" if s in unresolved else
                  "single" if len(values[s])==1 else "multiple") for s in names}
    out = pd.DataFrame([{"species":s, "external_status":status[s],
                         "external_set":"|".join(sorted(values[s])),
                         "external":next(iter(values[s])) if status[s]=="single" else ""}
                        for s in sorted(names)])
    return out, {"relevant_rows":rows, "unparsed_fields":unknown,
                 "species_status":pd.Series(list(status.values())).value_counts().to_dict()}

def source_data(src):
    pairs,sp = signed_original(src/"GBIF.zip",src/"ENV.zip")
    assert_ok(sp[["key","species","genus","source_hue9"]].notna().all().all(),
              "Source names missing")
    coords = pairs[["grid_x","grid_y"]].drop_duplicates().sort_values(["grid_x","grid_y"]).reset_index(drop=True)
    assert_ok(len(coords)==18577,"Original grid count changed")
    regions = assign_cells_broad_region(coords, src/"TDWG3.geojson")
    assert_ok(int(regions.region_strict.sum())==9288 and int(regions.region_moderate.sum())==10391,
              "Original TDWG3 coverage not reproduced")
    nm,dist,_=get_wcvp_source(src/"WCVP")
    x=match_gbif_to_wcvp(sp,nm)
    keep=regions.loc[regions.region_strict,["grid_x","grid_y","code"]]
    p=pairs.merge(keep,on=["grid_x","grid_y"],how="inner",validate="many_to_one")
    p=p.merge(x[["key","wcvp_accepted_plant_name_id"]],left_on="specieskey",right_on="key",how="left",validate="many_to_one")
    p=p.merge(dist.loc[dist.native_introduced_state.eq("native_at_TDWG3"),
                       ["wcvp_accepted_plant_name_id","tdwg_level3_code"]],
              left_on=["wcvp_accepted_plant_name_id","code"],
              right_on=["wcvp_accepted_plant_name_id","tdwg_level3_code"],
              how="inner",validate="many_to_one")
    assert_ok(len(p)==2271852 and p.specieskey.nunique()==34781 and
              int(p.occurrence_count.sum())==179284871 and
              not p[["specieskey","grid_x","grid_y"]].duplicated().any(),"Native membership source gate failed")
    p=p[["specieskey","grid_x","grid_y"]].copy()
    n=p.groupby(["grid_x","grid_y"]).size()
    assert_ok(len(n)==9195 and (n>=100).sum()==5389,"Native grid support changed")
    coords["zone"],_,_=geographic_regions({"cell_key":pd.MultiIndex.from_frame(coords[["grid_x","grid_y"]])})
    return sp,p,coords,n

def compare_turnover(sp,p,coords,parent_n,ext,min_n=20):
    # Every source comparison uses identical memberships, palette and edges.
    # Exact binomial matches are restricted to unique names on the photo side.
    unique=sp.loc[~sp.species.duplicated(keep=False)].copy()
    unique["photo"]=unique.source_hue9.map(PHOTO)
    m=unique.merge(ext,on="species",how="inner",validate="one_to_one")
    m["compatible"]=[a in b.split("|") if isinstance(a,str) else False
                     for a,b in zip(m.photo,m.external_set)]
    resolved=m.loc[m.external_status.ne("unresolved") & m.photo.notna()]
    s=m.loc[m.external_status.eq("single") & m.photo.notna()].copy()
    confusion=pd.crosstab(s.external,s.photo).reindex(index=PALETTE,columns=PALETTE,fill_value=0)
    native_keys=set(p.specieskey)
    s=s.loc[s.key.isin(native_keys)].sort_values("key").reset_index(drop=True)
    if s.empty:
        return {"matched_names":len(m),"status":"NO_NATIVE_SUPPORT"},confusion,[],[]
    q=p.loc[p.specieskey.isin(s.key)].merge(coords,on=["grid_x","grid_y"],validate="many_to_one")
    # Full native footprint of each common key remains fixed for the null.
    cells=coords[["grid_x","grid_y","zone"]].copy()
    gidx=pd.MultiIndex.from_frame(cells[["grid_x","grid_y"]])
    ii=gidx.get_indexer(pd.MultiIndex.from_frame(q[["grid_x","grid_y"]]))
    jj=pd.Index(s.key).get_indexer(q.specieskey)
    assert_ok((ii>=0).all() and (jj>=0).all(),"Membership indexing failed")
    M=sparse.csr_matrix((np.ones(len(ii)),(ii,jj)),shape=(len(cells),len(s)))
    assert_ok(M.nnz==len(q),"Duplicated common incidences")
    n=np.asarray(M.sum(axis=1)).ravel()
    footprint=np.asarray(M.sum(axis=0)).ravel()
    assert_ok((footprint>0).all(),"Missing common native footprint")
    parent=parent_n.reindex(gidx,fill_value=0).to_numpy()
    eligible=np.flatnonzero((n>=min_n)&(parent>=100))
    loc={(int(cells.grid_x[i]),int(cells.grid_y[i])):int(i) for i in eligible}
    zone=cells.zone.to_numpy(int)
    x=cells.grid_x.to_numpy(int); y=cells.grid_y.to_numpy(int)
    A=sparse.diags(1/np.maximum(n,1))@M
    # Genus / genus+native breadth+affinity exact conditional expectations.
    g=s.genus.to_numpy(str)
    footprint_bin=np.digitize(footprint,[2,6,21,101])
    zcount=np.column_stack([np.asarray(M[zone==z].sum(axis=0)).ravel() for z in range(6)])
    affinity=np.where(zcount.max(axis=1)/footprint>=.65,zcount.argmax(axis=1),6)
    groups={"global":np.zeros(len(s),int),
            "genus":pd.factorize(g,sort=True)[0],
            "strict":pd.factorize(pd.MultiIndex.from_arrays([g,footprint_bin,affinity]),sort=True)[0]}
    colours={name:np.eye(4)[[PALETTE.index(a) for a in s[name]]] for name in ("photo","external")}
    # Expected Q for signed membership differences under fixed label counts.
    # Sparse grouping and finite-population correction; no new p-values claimed.
    def expectation(D,Y,codes):
        G=sparse.csr_matrix((np.ones(len(codes)),(np.arange(len(codes)),codes)),
                            shape=(len(codes),int(codes.max())+1))
        N=np.asarray(G.sum(axis=0)).ravel()
        probs=(G.T@Y)/N[:,None]
        W=D@G
        v=np.divide(N*(1-(probs**2).sum(axis=1)),N-1,out=np.zeros_like(N),where=N>1)
        mu=W@probs
        out=(mu**2).sum(axis=1)+D.power(2)@(G@v)-W.power(2)@(v/N)
        return np.asarray(out).ravel()
    def edges(lag):
        pairs=[]
        for i in eligible:
            for dx,dy in ((lag,0),(0,lag)):
                j=loc.get((x[i]+dx,y[i]+dy))
                if j is not None and zone[j]==zone[i]:
                    pairs.append((int(i),j))
        return np.asarray(pairs,dtype=int).reshape(-1,2)
    laglist=(1,2,5,10,20)
    E={l:edges(l) for l in laglist}
    # identical origin and direction eligible at every lag.
    anchors=[]
    for i in eligible:
        for axis in (0,1):
            js=[loc.get((x[i]+(l if axis==0 else 0),y[i]+(l if axis==1 else 0))) for l in laglist]
            if all(j is not None and zone[j]==zone[i] for j in js):
                anchors.append((int(i),js))
    rows=[]
    for support in ("all_pairs","common_anchors"):
        for k,l in enumerate(laglist):
            e=E[l] if support=="all_pairs" else np.array([(i,js[k]) for i,js in anchors],int).reshape(-1,2)
            if not len(e):
                continue
            D=(A[e[:,0]]-A[e[:,1]]).tocsr()
            species_tv=np.asarray(abs(D).sum(axis=1)).ravel()/2
            for name,Y in colours.items():
                C=D@Y
                tv=abs(C).sum(axis=1)/2
                r={"support":support,"lag_km":l*100,"label_source":name,"pairs":len(e),
                   "species_tv":float(species_tv.mean()),"colour_tv":float(tv.mean()),
                   "tv_ratio":float(tv.sum()/species_tv.sum()) if species_tv.sum()>0 else None,
                   "observed_Q":float((C**2).sum(axis=1).mean())}
                for model,codes in groups.items():
                    r["expected_Q_"+model]=float(expectation(D,Y,codes).mean())
                rows.append(r)
    # geographically external species-label transfer (same cohort; 6 sectors),
    # no use of target species labels or environmental covariates to fit priors.
    transfer=[]
    for z in range(6):
        target=eligible[zone[eligible]==z]
        test=np.flatnonzero(zcount[:,z]>0)
        train=np.flatnonzero(zcount[:,z]==0)
        if not len(target) or not len(train):
            continue
        assert_ok(A[target][:,train].nnz==0,"Target label leakage")
        for name,Y in colours.items():
            prior=(Y[train].sum(axis=0)+.5)/(len(train)+2.)
            means=np.tile(prior,(len(s),1))
            for gg in np.unique(g[train]):
                tr=train[g[train]==gg]
                te=test[g[test]==gg]
                means[te]=(Y[tr].sum(axis=0)+5*prior)/(len(tr)+5.)
            observed=A[target]@Y
            pred=A[target]@means
            base=float(((observed-prior)**2).mean())
            mse=float(((observed-pred)**2).mean())
            transfer.append({"zone":z,"label_source":name,"cells":len(target),
                             "train_keys":len(train),"test_keys":len(test),
                             "test_keys_with_training_congener":int(np.isin(g[test],g[train]).sum()),
                             "global_mse":base,"genus_mse":mse,
                             "relative_gain":1-mse/base if base>0 else None})
    meta={"matched_names":len(m),"matched_unresolved":int(m.external_status.eq("unresolved").sum()),
          "matched_multi":int(m.external_status.eq("multiple").sum()),
          "matched_single":int(m.external_status.eq("single").sum()),
          "matched_photo_outside_palette":int(m.photo.isna().sum()),
          "set_compatibility_n":len(resolved),
          "set_compatible":int(resolved.compatible.sum()),
          "single_class_n":int(confusion.to_numpy().sum()),
          "single_class_agree":int(np.trace(confusion.to_numpy())),
          "common_native_keys":len(s),"common_native_incidences":M.nnz,
          "eligible_parent_cells":len(eligible),"minimum_common_keys":min_n,
          "common_anchors":len(anchors)}
    return meta,confusion,rows,transfer

def self_test():
    assert parse_value("white, creamy")=={"white"}
    assert parse_value("blue, purple")=={"blue_purple"}
    assert parse_value("red, white")=={"red_pink","white"}
    assert parse_value("white, green") is None
    d=pd.DataFrame({"accepted_species":["Genus alpha","Genus alpha","Genus beta","Genus gamma"],
                    "source_excerpt":["petal colour: white","corolla colour: cream","flower colour: red","petal colour: red, green"]})
    x,_=external_sets(d,{"petal","corolla"})
    assert x.set_index("species").external_status.to_dict()=={"Genus alpha":"single","Genus gamma":"unresolved"}
    y,_=external_sets(d,{"petal","corolla","flower"})
    assert y.set_index("species").external.to_dict()["Genus beta"]=="red_pink"
    print("SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source",type=Path)
    p.add_argument("--out",type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    self_test()
    if a.self_test:
        return
    a.out.mkdir(parents=True,exist_ok=False)
    b=a.source/"BHL.csv.gz"
    assert_ok(digest(b)==BHL_SHA,"Independent botanical archive hash changed")
    e=pd.read_csv(b,dtype=str,keep_default_na=False)
    assert_ok(len(e)==27095 and e.source_provider.eq("nhm_adept_bhl_2026").all(),"Archived BHL evidence drift")
    e=e.loc[e.trait_name.eq("flower_primary_color")].copy()
    assert_ok(len(e)==21712,"Archived BHL colour count drift")
    sp,native,coords,n=source_data(a.source)
    report={"source_sha256":BHL_SHA,"original_bhl_colour_rows":len(e),
            "native_parent_keys":34781,"native_parent_incidences":2271852,
            "external_reference":"NLP-derived BHL description evidence; not expert image truth",
            "analysis":"same-membership four-class comparison, descriptive exact expectations and 6-sector label transfer",
            "cohorts":{},"new_photo_downloads":0,"source_labels_changed":False}
    for name,fields in [("explicit_perianth",{"petal","corolla"}),
                        ("include_generic_flower",{"petal","corolla","flower"})]:
        ext,st=external_sets(e,fields)
        report["cohorts"][name]={"reference":st,"thresholds":{}}
        for threshold in (20,50):
            meta,cm,rows,transfer=compare_turnover(sp,native,coords,n,ext,threshold)
            tag=f"{name}_{threshold}"
            cm.to_csv(a.out/f"{tag}_confusion.csv")
            pd.DataFrame(rows).to_csv(a.out/f"{tag}_turnover.csv",index=False)
            pd.DataFrame(transfer).to_csv(a.out/f"{tag}_transfer.csv",index=False)
            report["cohorts"][name]["thresholds"][str(threshold)]=meta
            print("COHORT",tag,json.dumps(meta,sort_keys=True,default=int),flush=True)
            if rows:
                print(pd.DataFrame(rows).to_string(index=False),flush=True)
            if transfer:
                print(pd.DataFrame(transfer).to_string(index=False),flush=True)
    report["output_sha256"]={f.name:digest(f) for f in sorted(a.out.glob("*.csv"))}
    (a.out/"receipt.json").write_text(json.dumps(report,indent=2,sort_keys=True,default=int)+"\n")
    print("MOIS_INDEPENDENT_BHL_RESULT",json.dumps(report,sort_keys=True,default=int),flush=True)

if __name__=="__main__":
    main()
