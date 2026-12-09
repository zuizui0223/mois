#!/usr/bin/env python3
"""Source-first qualification of independent general-flower descriptions.

Baseflor and WA FloraBase are separately retained, never pooled. The island
incremental archive is selected, not a full flora. An optional original
Baseflor workbook is admitted only at the pre-existing exact SHA256.
Do not open biological prediction outcomes until support is fixed.
"""
import argparse,hashlib,json,re
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scripts.analysis.mois_independent_bhl_matched_turnover_20261206 import (
    BHL_SHA,PALETTE,PHOTO,TOKEN,BINOMIAL,source_data,digest,assert_ok,
    get_wcvp_source,match_gbif_to_wcvp)
from scripts.analysis.mois_crossrepo_phylogenetic_memory_20261209 import read_tree
from scripts.analysis.mois_phylogenetic_geographic_transfer_20261209 import memberships
from scripts.analysis.mois_bhl_accepted_identity_guard_20261208 import guard_masks

ARCHIVE_GIT_BLOB="4705c6db4f7c61d99dd75ab33f71a2b08673f180"
BASEFLOR_SHA="ffdb16bc5f9ca45b94994ba2205cc8c0661bf1c306bffd71c1c3ff2cff40629b"
PROVIDERS=("baseflor_2023_10","florabase_western_australia")
FRENCH={"blanc":"white","jaune":"yellow_orange","rose":"red_pink","bleu":"blue_purple",
        "orange":"yellow_orange","rouge":"red_pink","violet":"blue_purple"}
MONTH=r"(?:jan(?:uary)?|feb(?:ruary)?|mar(?:ch)?|apr(?:il)?|may|jun(?:e)?|jul(?:y)?|aug(?:ust)?|sep(?:t(?:ember)?)?|oct(?:ober)?|nov(?:ember)?|dec(?:ember)?)"
DATE=re.compile(r",\s*(?="+MONTH+r"\b)",re.I)
LAGS=(1,2,5,10,20)
GUARD=5
# Structural support thresholds are fixed before these outputs. They are a
# new replication-eligibility gate, not a retroactive change to BHL.
MIN_DONORS=11
MIN_REGIONAL_EDGES=11
MIN_REGIONS=6
MIN_TIPS=100
MIN_CLASS=5

def baseflor_value(v):
    terms=[a.strip().casefold() for a in v.split(",")]
    return {FRENCH[a] for a in terms} if terms and all(a in FRENCH for a in terms) else None

def florabase_value(v):
    # A complete short Fl. colour clause followed, optionally, by a
    # phenology date. Reject unrecognized colour/qualifier words rather than
    # recovering only the known tokens. No inference about petals vs bracts.
    if not re.match(r"^Fl\.\s*",v,re.I):return None
    v=re.sub(r"^Fl\.\s*","",v,flags=re.I).strip()
    parts=DATE.split(v,maxsplit=1)
    colours=parts[0].strip().casefold()
    if len(parts)>1:
        date=parts[1].strip().casefold()
        # Only date words and punctuation can follow the colour clause.
        if re.sub(MONTH+r"|\b(?:to|or|and)\b|[\s,;/\-–]","",date):return None
    terms=[a for a in re.split(r"\s*(?:/|&|,|\-|\bor\b|\band\b|\bto\b)\s*",colours) if a]
    return {TOKEN[a] for a in terms} if terms and all(a in TOKEN for a in terms) else None

def resolve(records,parser):
    d=defaultdict(set);bad=set();raw=defaultdict(int)
    for name,value in records:
        if not BINOMIAL.fullmatch(name):continue
        raw[name]+=1;res=parser(value)
        if res is None:bad.add(name)
        else:d[name].update(res)
    return pd.DataFrame([{"species":n,"external_status":"unresolved" if n in bad else "single" if len(d[n])==1 else "multiple",
                  "external_set":"|".join(sorted(d[n])),"external":next(iter(d[n])) if n not in bad and len(d[n])==1 else "",
                  "source_rows":raw[n]} for n in sorted(raw)])

def inspect(s,p,coords,parent_n,parent,accepted_ids,tag,frame):
    # All known prior BHL names are excluded by exact source name and
    # uniquely mapped accepted IDs before opening any prediction response.
    M,n,elig,A=memberships(s,p,coords,parent_n)
    zone=coords.zone.to_numpy(int);xy=coords[["grid_x","grid_y"]].to_numpy(int)
    loc={tuple(xy[i]):int(i) for i in elig}
    edges=[];anchors=0
    for i in elig:
        for axis in (0,1):
            js=[loc.get((xy[i,0]+(l if axis==0 else 0),xy[i,1]+(l if axis==1 else 0))) for l in LAGS]
            js=[j if j is not None and zone[j]==zone[i] else None for j in js]
            anchors+=int(all(j is not None for j in js))
            for l,j in zip(LAGS,js):
                if j is not None:edges.append((i,j,l))
    e=np.asarray(edges,int).reshape(-1,3)
    ids=accepted_ids.reindex(s.key).to_numpy(str)
    assert_ok(len(set(ids))==len(ids),"Accepted identity duplicate")
    zcounts=np.column_stack([np.asarray(M[zone==z].sum(axis=0)).ravel() for z in range(6)])
    parent_by_cell=parent.groupby("cell")["id"].agg(set)
    parent_by_sector={z:set(parent.loc[parent.zone==z,"id"]) for z in range(6)}
    folds=[]
    for z in range(6):
        te=e[zone[e[:,0]]==z] if len(e) else e
        t=np.unique(te[:,:2]) if len(te) else np.array([],int)
        banned=set(parent_by_sector[z])
        if len(t):
            pos=xy[t];rep=np.concatenate([pos,pos+[348,0],pos-[348,0]])
            near=cKDTree(rep).query(xy,p=np.inf)[0]<=GUARD
            for cell in np.flatnonzero(near):
                if cell in parent_by_cell.index:banned.update(parent_by_cell.loc[cell])
        train=guard_masks(zcounts[:,z]>0,ids,banned)["parent_identity"] if len(s) else np.array([],bool)
        assert_ok(not len(t) or A[t][:,train].nnz==0,"Donor overlap")
        classes={a:{k:int((s.loc[train,a]==k).sum()) for k in PALETTE} for a in ("photo","external")}
        congeneric=int(np.isin(s.genus.to_numpy()[zcounts[:,z]>0],s.genus.to_numpy()[train]).sum())
        ok=len(te)>=MIN_REGIONAL_EDGES and int(train.sum())>=MIN_DONORS and all(min(x.values())>=1 for x in classes.values())
        folds.append({"provider":tag,"frame":frame,"zone":z,"eligible_cells":int((zone[elig]==z).sum()),
            "pairs":len(te),"target_endpoint_cells":len(t),"target_sector_keys":int((zcounts[:,z]>0).sum()),
            "train_keys":int(train.sum()),"target_keys_with_training_congener":congeneric,
            "photo_train_classes":classes["photo"],"external_train_classes":classes["external"],"structural_pass":bool(ok)})
    counts={a:{k:int((s[a]==k).sum()) for k in PALETTE} for a in ("photo","external")}
    eligible_regions=sum(x["structural_pass"] for x in folds)
    ok=len(s)>=MIN_TIPS and all(min(x.values())>=MIN_CLASS for x in counts.values()) and eligible_regions>=MIN_REGIONS
    meta={"provider":tag,"frame":frame,"exact_tree_keys":len(s),"native_incidences":int(M.nnz),"families":int(s.family.nunique()),
        "eligible_cells":len(elig),"pairs":len(e),"common_anchors":anchors,
        "pairs_by_lag":{str(l*100):int((e[:,2]==l).sum()) for l in LAGS},
        "class_counts":counts,"regions_with_structural_support":eligible_regions,
        "status":"PASS_STRUCTURAL_REPLICATION_SUPPORT" if ok else "HOLD_INSUFFICIENT_STRUCTURAL_REPLICATION_SUPPORT"}
    return meta,folds

def self_test():
    assert baseflor_value("blanc, blanc")=={"white"}
    assert baseflor_value("blanc, vert") is None
    assert florabase_value("Fl. white-cream, Jul to Oct")=={"white"}
    assert florabase_value("Fl. pink/white, Apr to Oct")=={"red_pink","white"}
    assert florabase_value("Fl. yellow-green, Apr to Jun") is None
    assert florabase_value("Fl. yellow, Aug, green anthers") is None
    print("FLORA_SUPPORT_SELF_TEST_PASS",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--source",type=Path);ap.add_argument("--out",type=Path);ap.add_argument("--self-test",action="store_true");a=ap.parse_args()
    self_test()
    if a.self_test:return
    b=a.source/"scale.csv.gz";data=b.read_bytes()
    gh=hashlib.sha1(b"blob "+str(len(data)).encode()+b"\x00"+data).hexdigest()
    assert_ok(gh==ARCHIVE_GIT_BLOB,"Island incremental evidence Git identity")
    ev=pd.read_csv(b,dtype=str,keep_default_na=False)
    assert_ok(len(ev)==13227 and ev.source_record_id.is_unique,"Archive row count")
    assert_ok(digest(a.source/"BHL.csv.gz")==BHL_SHA,"Prior BHL source")
    old=pd.read_csv(a.source/"BHL.csv.gz",dtype=str,keep_default_na=False)
    assert_ok(len(old)==27095,"Prior BHL source rows")
    prior_names=set(old.loc[old.trait_name=="flower_primary_color","accepted_species"])
    # Map all BHL names with an unambiguous exact source WCVP crosswalk,
    # rather than excluding only the earlier 732/1149 tree cohort.
    sp,p,coords,parent_n=source_data(a.source);tips,ed=read_tree(a.source)
    nm,_,_=get_wcvp_source(a.source/"WCVP")
    ids=match_gbif_to_wcvp(sp,nm).set_index("key").wcvp_accepted_plant_name_id
    nm=nm.loc[nm.wcvp_match_state.eq("unique_exact_name_to_accepted_id")&nm.wcvp_accepted_plant_name_id.ne(""),["source_species_exact_binomial","wcvp_accepted_plant_name_id"]].drop_duplicates()
    n=nm.groupby("source_species_exact_binomial").wcvp_accepted_plant_name_id.nunique()
    nm=nm.loc[nm.source_species_exact_binomial.isin(n.index[n.eq(1)])]
    prior_ids=set(nm.loc[nm.source_species_exact_binomial.isin(prior_names),"wcvp_accepted_plant_name_id"])
    par=p.copy();par["id"]=par.specieskey.map(ids);assert_ok(par.id.notna().all(),"Parent accepted IDs")
    ix=pd.MultiIndex.from_frame(coords[["grid_x","grid_y"]])
    par["cell"]=ix.get_indexer(pd.MultiIndex.from_frame(par[["grid_x","grid_y"]]))
    assert_ok((par.cell>=0).all(),"Parent cell");par["zone"]=coords.zone.to_numpy()[par.cell.to_numpy()]
    parent=par[["id","cell","zone"]].drop_duplicates()
    uniq=sp.loc[~sp.species.duplicated(keep=False)].copy();uniq["photo"]=uniq.source_hue9.map(PHOTO);uniq["accepted_id"]=uniq.key.map(ids)
    packages=[]
    for provider in PROVIDERS:
        e=ev.loc[ev.source_provider.eq(provider)&ev.trait_name.eq("flower_primary_color")].copy()
        assert_ok(e.evidence_scope.eq("species_direct").all() and e.name_match_method.eq("accepted_name_exact").all(),"Source semantic metadata")
        if provider=="baseflor_2023_10":
            assert_ok(e.source_excerpt.str.startswith("couleur_fleur:").all(),"Baseflor field")
            records=list(zip(e.accepted_species,e.source_excerpt.str.replace(r"^couleur_fleur:\s*","",regex=True)))
            x=resolve(records,baseflor_value)
        else:
            x=resolve(list(zip(e.accepted_species,e.source_excerpt)),florabase_value)
        packages.append((provider,"island_incremental_archive",x,len(e)))
    # Full workbook is a separately predeclared access branch; no silent
    # fallback, no use of a different version if exact bytes fail.
    workbook=a.source/"baseflor.xlsx"
    workbook_status="UNAVAILABLE_EXACT_WORKBOOK"
    if workbook.exists() and digest(workbook)==BASEFLOR_SHA:
        raw=pd.read_excel(workbook,sheet_name="baseflor",dtype=str).fillna("")
        q=raw.loc[raw.rang_taxinomique.eq("esp")&raw.couleur_fleur.ne("")]
        x=resolve(list(zip(q.nomH,q.couleur_fleur)),baseflor_value)
        packages.append(("baseflor_2023_10","full_exact_workbook",x,len(q)))
        workbook_status="RECOVERED_EXACT_WORKBOOK"
    inventory=[];meta=[];folds=[];qual=[]
    for provider,frame,x,nrows in packages:
        m=uniq.merge(x,on="species",how="inner",validate="one_to_one")
        common=m.loc[m.external_status.eq("single")&m.photo.notna()&m.key.isin(set(p.specieskey))].copy()
        assert_ok(common.accepted_id.notna().all(),"Native identity")
        common["excluded_prior_BHL"]=common.species.isin(prior_names)|common.accepted_id.isin(prior_ids)
        common["duplicate_accepted_identity"]=common.accepted_id.duplicated(keep=False)
        q=common.loc[~common.excluded_prior_BHL&~common.duplicate_accepted_identity].copy()
        tree=q.merge(tips[["tip","binomial","family"]],left_on="species",right_on="binomial",validate="one_to_one").sort_values("key").reset_index(drop=True)
        assert_ok(not tree.accepted_id.isin(prior_ids).any() and not tree.species.isin(prior_names).any(),"Prior BHL overlap")
        status_counts=x.external_status.value_counts().to_dict()
        inv={"provider":provider,"frame":frame,"flower_colour_source_rows":nrows,"source_binomials":len(x),
             "single":int(status_counts.get("single",0)),"multiple":int(status_counts.get("multiple",0)),"unresolved":int(status_counts.get("unresolved",0)),
             "exact_photo_matches":len(m),"common_native_single_keys":len(common),
             "excluded_prior_BHL":int(common.excluded_prior_BHL.sum()),"duplicate_accepted_keys":int(common.duplicate_accepted_identity.sum()),
             "new_native_keys":len(q),"exact_tree_keys":len(tree),"source_organ_scope":"generic_flower_not_petal_corolla"}
        inventory.append(inv)
        r,f=inspect(tree,p,coords,parent_n,parent,ids,provider,frame)
        meta.append(r);folds.extend(f)
        # Store only identifiers and eligibility, not external raw descriptions
        # or biological outcome estimates.
        qual.extend({"provider":provider,"frame":frame,"key":str(z.key),"species":z.species,"wcvp_id":str(z.accepted_id),"tip":int(z.tip),"family":z.family,"genus":z.genus} for z in tree.itertuples(index=False))
        print("SUPPORT",json.dumps(inv),json.dumps(r),flush=True)
    a.out.mkdir(parents=True,exist_ok=False)
    for name,rows in [("inventory",inventory),("support",meta),("folds",folds),("qualified_tip_identity",qual)]:
        pd.DataFrame(rows).to_csv(a.out/f"{name}.csv",index=False)
    report={"status":"COMPLETE_SOURCE_QUALIFICATION","archive_git_blob":gh,"archive_sha256":digest(b),"archive_rows":len(ev),
         "workbook_status":workbook_status,"expected_workbook_sha256":BASEFLOR_SHA,
         "prior_BHL_colour_names_excluded":len(prior_names),"prior_BHL_mapped_ids_excluded":len(prior_ids),
         "inventory":inventory,"support":meta,"folds":folds,
         "fixed_gates":{"min_donors":MIN_DONORS,"min_edges_per_sector":MIN_REGIONAL_EDGES,"required_sectors":MIN_REGIONS,
                        "min_exact_tips":MIN_TIPS,"min_count_per_class":MIN_CLASS,"min_keys_per_cell":20,"min_parent_keys":100,"guard_cells":GUARD},
         "prediction_outcomes_opened":False,"new_occurrence_source":False,
         "files_sha256":{f.name:digest(f) for f in sorted(a.out.glob("*.csv"))}}
    (a.out/"receipt.json").write_text(json.dumps(report,indent=2,allow_nan=False,default=int)+"\n")
    print("MOIS_FLORA_SUPPORT_RESULT",json.dumps(report,allow_nan=False,default=int),flush=True)
if __name__=="__main__":main()
