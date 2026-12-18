"""Aggregate diagnostic only. No individual names, keys or photos exported."""
from pathlib import Path
import json
from zipfile import ZipFile
import pandas as pd
from scripts.analysis.mois_baseflor_local_moisture_partition_20261211 import qualify
from scripts.analysis.mois_independent_bhl_matched_turnover_20261206 import source_data, PHOTO, external_sets

src=Path('source')
sp,p,_,_=source_data(src)
print('TOP',sp.mean9_top.value_counts(dropna=False).head(16).to_dict())
print('WHITE',sp.observed_mean_white.describe().to_dict())
with ZipFile(src/'GBIF.zip') as z:
    orig=pd.read_csv(z.open('all_37104_accepted_species_grid_coverage_and_photo9.csv.gz'),compression='gzip',dtype=str)
    print('ORIG',list(orig.columns),json.loads(z.read('receipt.json'))['source_colxr_accepted_zip_sha256'])
    if {'key','source_hue9','hue_status'}<=set(orig):
        cols=['source_hue9','hue_status']
        assert orig.key.is_unique and len(orig)==37104
        assert orig.set_index('key')[cols].sort_index().eq(sp.set_index('key')[cols].sort_index()).all().all()
        print('MATCH 37104')
for name in ['GBIF','ENV']:
    with ZipFile(src/(name+'.zip')) as z:
        print(name,z.namelist()[:20],list(json.loads(z.read('receipt.json'))))
u=sp[~sp.species.duplicated(False)].copy()
u['photo']=u.source_hue9.map(PHOTO)
e=pd.read_csv(src/'BHL.csv.gz',dtype=str,keep_default_na=False)
e=e[e.trait_name.eq('flower_primary_color')]
ext,_=external_sets(e,{'petal','corolla'})
s=u.merge(ext,on='species',validate='1:1')
s=s[s.external_status.eq('single') & s.photo.notna() & s.key.isin(p.specieskey)]
b=qualify(src)[0]
result={}
def audit(tag,d):
    x,y=d.photo,d.external
    w=x.eq('white')
    v=y.eq('white')
    row=[len(d),int(x.eq(y).sum()),int((w&v).sum()),int((w&~v).sum()),int((~w&v).sum()),int((~w&~v&x.ne(y)).sum())]
    print('PAIR',tag,row)
    result[tag]=dict(counts_n_equal_bothWhite_photoOnly_textOnly_otherMismatch=row,
                     photo_rows_external_cols=pd.crosstab(x,y).T.to_dict())
    return row
for name,d,n,eq in [('BHL',s,1129,700),('Baseflor',b,686,455)]:
    assert audit(name,d)[:2]==[n,eq]
    print('TABLE',name,pd.crosstab(d.photo,d.external).to_string())
    assert d.key.is_unique and d.external.notna().all()
    assert int(d.photo.eq("white").sum()) == (679 if name=="BHL" else 398)
    assert int(d.external.eq("white").sum()) == (383 if name=="BHL" else 201)
    alt=d.mean9_top.map(PHOTO)
    t=d[alt.notna()].copy()
    if len(t):
        audit(name+'_same_original',t)
        new=t.assign(photo=alt.loc[t.index])
        audit(name+'_same_mean',new)
        before=t.photo.eq(t.external)
        after=new.photo.eq(t.external)
        row=[len(d)-len(t),int(t.photo.ne(new.photo).sum()),int((~before&after).sum()),int((before&~after).sum())]
        print('SWAP',name,row)
        result[name]['excluded_changed_resolved_introduced']=row
    for tag,idx in [('photoOnly',d.photo.eq('white')&d.external.ne('white')),('both',d.photo.eq('white')&d.external.eq('white'))]:
        v=pd.to_numeric(d.loc[idx,'observed_mean_white'],errors='coerce').dropna()
        if len(v):
            stat=[len(v),float(v.median()),int(v.ge(.8).sum())]
            print('WHITELEVEL',name,tag,stat)
            result[name][tag+'_white_n_median_ge08']=stat
    for c in d.columns:
        if str(d[c].dtype) in ('object','string','category','str') and d[c].eq('provisional_single').any():
            assert d[c].notna().all()
            for k,g in d.groupby(c,observed=True):
                audit(name+'_'+str(k),g)
            break
    else:
        print('No status field found',name)
Path('audit.json').write_text(json.dumps(result,indent=2))
