"""Aggregate diagnostic only. No individual names, keys or photos exported."""
from pathlib import Path
import json
from zipfile import ZipFile
import pandas as pd
from scripts.analysis.mois_baseflor_local_moisture_partition_20261211 import qualify
from scripts.analysis.mois_independent_bhl_matched_turnover_20261206 import source_data, PHOTO, external_sets

src=Path('source')
sp,p,_,_=source_data(src)
print('FIELDS',list(sp.columns))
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
    for c in d.columns:
        if str(d[c].dtype) in ('object','string','category','str') and d[c].eq('provisional_single').any():
            assert d[c].notna().all()
            for k,g in d.groupby(c,observed=True):
                audit(name+'_'+str(k),g)
            break
    else:
        print('No status field found',name)
Path('audit.json').write_text(json.dumps(result,indent=2))
