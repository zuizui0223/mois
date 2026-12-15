#!/usr/bin/env python3
"""Recreate the frozen MOIS review pool from original signed data, then audit access.
Never export observation IDs, coordinates, raw API replies, or image bytes.
This is a technical access audit, NOT a flower/petal review or ecological test.
"""
import argparse,hashlib,io,json,re,time,zipfile
from collections import Counter
from pathlib import Path
from urllib.parse import urlsplit,urlunsplit
import numpy as np,pandas as pd
from pyproj import Transformer
from sklearn.neighbors import BallTree
from PIL import Image
import requests
from scripts.analysis.mois_native_hue9_whitefixed8_georegion_null_20261121 import source_guild_rows

PIN={
 'gbif':('422f6d6489e61c6e57c5d51db614e47f613039781a901e3fd3481c13b2b085c2','all_37104_accepted_species_grid_coverage_and_photo9.csv.gz','6ce4ac5289dccfdfce3dae946de3b1617bbc646eba76de75086c59795e5a4603'),
 'obs':('66add2828a81a4fafd4def0f542aace00bcaec5a8faca5cd18e26c1ee8aa4593','canonical_observations_climate.csv.gz','f033661d76e07898a5c13199a55c5d0ce6e55353daa48b0058c456979e90644c'),
 'native':('c031cf8fe3f80d6cf868ee20477fdb4c550b836435b79ae16d75e771c564f951','native_photo9_georegion_cells.csv.gz','e07c5906c10bc6944189053ee11ef35da6b76f0f93365b74ac0d13f1d71b327e')
}
WCVP_SHA='c10d8fc7bf39b0cb404d5eaa09e3e520596b8d1a9284e643dd007d5b485a93cf'
TDWG_SHA='c172bcf6aba20e19477adc60aebf0023068f0175dca8480f0760b090dcf64840'
PAIR_SHA='e00b0408055984abfe4ec0ff0a24833fc148888afd1ea0e0c9b270a077d08b11'
ID_SHA='8ebafc9796cd9ad16b6901b0ef42216f99a4052ae999c70d38b8f3d60a18ee07'
HUES='white yellow orange red pink magenta purple blue bronze'.split()
HOSTS={'inaturalist-open-data.s3.amazonaws.com','static.inaturalist.org','www.inaturalist.org','inaturalist.org'}
LICENSES={'cc0','cc-by','cc-by-sa','cc-by-nc','cc-by-nc-sa','cc-by-nd','cc-by-nc-nd'}
UA='MOIS research source-identity and image-access QA/1.0'

def sha(x):return hashlib.sha256(x).hexdigest()
def guard(ok,msg):
    if not ok:raise ValueError(msg)
def read_csv(root,k):
    outer,member,inner=PIN[k]
    p=root/(k+'.zip');guard(sha(p.read_bytes())==outer,'Outer SHA '+k)
    with zipfile.ZipFile(p) as z:b=z.read(member)
    guard(sha(b)==inner,'Inner SHA '+k)
    return pd.read_csv(io.BytesIO(b),compression='gzip',dtype=str,keep_default_na=False)

def reconstruct(root):
    cat=read_csv(root,'gbif');ref=read_csv(root,'native')
    guard(len(cat)==37104 and cat.key.is_unique and cat.species.is_unique,'Catalogue drift')
    coords=ref[['grid_x','grid_y']].astype(int)
    guard(len(coords)==18577 and not coords.duplicated().any(),'Coordinate source drift')
    with zipfile.ZipFile(root/'gbif.zip') as z:b=z.read('all_37104_species_x_EPSG6933_100km_cells.parquet')
    guard(sha(b)==PAIR_SHA,'GBIF pair member SHA')
    pairs=pd.read_parquet(io.BytesIO(b),columns=['specieskey','grid_x','grid_y','occurrence_count'])
    pairs['specieskey']=pairs.specieskey.astype(str)
    guard(len(pairs)==5493931 and pairs.occurrence_count.sum()==396142825,'GBIF pair counts')
    wcvp=root/'wcvp';wcvp.mkdir()
    guard(sha((root/'wcvp.zip').read_bytes())==WCVP_SHA,'WCVP outer SHA')
    with zipfile.ZipFile(root/'wcvp.zip') as z:
        for n in ['mois350399_wcvp_TDWG3_source_only_taxon_native_receipt.json','mois350399_wcvp_accepted_native_distribution_TDWG3.csv.gz','mois350399_wcvp_source_taxon_exact_name_resolution.csv.gz']:
            (wcvp/n).write_bytes(z.read(n))
    guard(sha((root/'tdwg.geojson').read_bytes())==TDWG_SHA,'TDWG SHA')
    cohorts,audit=source_guild_rows(pairs,cat,coords,wcvp,root/'tdwg.geojson',coords)
    native=cohorts['strict_native'];ci=native['cell_index'];si=native['species_index']
    n=len(cat);h=cat.source_hue9.map({k:i for i,k in enumerate(HUES)}).to_numpy(int)
    count=np.bincount(ci.astype(np.int64)*9+h[si],minlength=len(coords)*9).reshape(-1,9)
    guard(len(ci)==2271852 and len(np.unique(si))==34781,'Native pair counts')
    guard(np.array_equal(count,ref[[f'strict_native_observed_{k}_species' for k in HUES]].to_numpy(int)),'Native counts not exactly replayed')
    d=read_csv(root,'obs')
    guard(len(d)==1032882 and d.observation_id.is_unique and d.photo_id.is_unique,'Observation source drift')
    d=d[d.source_subarm.eq('historical_main')&d.strict9.eq('True')].copy()
    guard(len(d)==304668,'Strict historical count')
    cat['si']=np.arange(n)
    x=cat[~cat.inat_taxon_id.duplicated(False)][['si','inat_taxon_id','species']]
    d=d.merge(x,on='inat_taxon_id',validate='many_to_one')
    guard(len(d)==283422,'Taxon match count')
    d['date']=pd.to_datetime(d.observed_on,errors='coerce')
    d['lat']=pd.to_numeric(d.latitude,errors='coerce');d['lon']=pd.to_numeric(d.longitude,errors='coerce')
    d=d[d.date.dt.year.between(2019,2025)&d.lat.between(-90,90)&d.lon.between(-180,180)].copy()
    guard(len(d)==221753,'Dated count')
    d['genus']=d.species.str.split().str[0]
    d['year']=d.date.dt.year.astype(int);d['day']=d.date.dt.dayofyear.astype(int)
    xx,yy=Transformer.from_crs('EPSG:4326','EPSG:6933',always_xy=True).transform(d.lon.to_numpy(),d.lat.to_numpy())
    ix=pd.MultiIndex.from_frame(coords).get_indexer(pd.MultiIndex.from_arrays([np.floor(xx/100000).astype(int),np.floor(yy/100000).astype(int)]))
    ok=(ix>=0)&np.isin(ix.astype(np.int64)*n+d.si.to_numpy(np.int64),ci.astype(np.int64)*n+si)
    q=d[ok].reset_index(drop=True)
    guard(len(q)==90610 and q.species.nunique()==7287,'Native observation replay failed')
    focal=set();pool=set()
    for year,t in q.groupby('year',sort=True):
        r=np.deg2rad(t[['lat','lon']].to_numpy());tree=BallTree(r,metric='haversine')
        g=t.genus.to_numpy();sp=t.si.to_numpy();day=t.day.to_numpy();idx=t.index.to_numpy()
        for start in range(0,len(t),1000):
            for j,ns in enumerate(tree.query_radius(r[start:start+1000],r=1/6371.0088),start=start):
                ns=ns[(g[ns]!=g[j])&(np.abs(day[ns]-day[j])<=7)]
                if len(np.unique(sp[ns]))>=10:
                    focal.add(int(idx[j]));pool.add(int(idx[j]));pool.update(int(k) for k in idx[ns])
    p=q.loc[sorted(pool)].copy()
    guard(len(focal)==47 and len(p)==143 and p.photo_id.is_unique and p.observation_id.is_unique,'Priority support changed')
    guard(sha(('\n'.join(sorted(p.photo_id))+'\n').encode())==ID_SHA,'Priority photo-ID hash mismatch; STOP before network')
    return p

def getjson(session,url,params=None):
    time.sleep(1.2)
    try:
        with session.get(url,params=params,timeout=(10,35),stream=True) as r:
            if r.status_code!=200:return None,'http_'+str(r.status_code)
            raw=bytearray()
            for b in r.iter_content(65536):
                raw.extend(b)
                if len(raw)>12*1024*1024:return None,'metadata_size_limit'
            obj=json.loads(raw)
            return obj,'ok'
    except Exception as e:return None,type(e).__name__

def safe_medium(url,photo):
    p=urlsplit(url)
    if p.scheme!='https' or p.hostname not in HOSTS or p.username or p.password:return None
    m=re.fullmatch(r'/photos/(\d+)/(?:square|small|medium|large|original)\.(jpe?g|png|webp)',p.path,re.I)
    if not m or m.group(1)!=photo:return None
    return urlunsplit(('https',p.netloc,'/photos/'+photo+'/medium.'+m.group(2),'',''))

def image_access(session,url,photo):
    time.sleep(.55)
    try:
        with session.get(url,stream=True,timeout=(10,30),allow_redirects=False) as r:
            if r.status_code!=200:return 'http_'+str(r.status_code),None
            raw=bytearray()
            for b in r.iter_content(65536):
                raw.extend(b)
                if len(raw)>8*1024*1024:return 'image_size_limit',None
        with Image.open(io.BytesIO(raw)) as im:
            im.verify()
        with Image.open(io.BytesIO(raw)) as im:
            im.load();w,h=im.size
        if min(w,h)<1:return 'invalid_dimensions',None
        return 'decoded',{'sha256':sha(raw),'size':len(raw),'width':w,'height':h}
    except Exception as e:return type(e).__name__,None

def audit(p,out):
    session=requests.Session();session.headers['User-Agent']=UA
    num=sorted(p.loc[p.observation_id.str.isdecimal(),'observation_id'])
    uu=sorted(p.loc[~p.observation_id.str.isdecimal(),'observation_id'])
    guard(len(num)==138 and len(uu)==5,'ID namespace drift')
    index={};calls=Counter()
    def register(o):
        for key in (str(o.get('id','')),str(o.get('uuid',''))):
            if key:index[key]=o
    for start in range(0,len(num),20):
        data,status=getjson(session,'https://api.inaturalist.org/v1/observations/'+','.join(num[start:start+20]),{'per_page':200})
        calls[status]+=1
        for o in (data or {}).get('results',[]):register(o)
    for u in uu:
        guard(bool(re.fullmatch(r'[0-9a-fA-F-]{36}',u)),'Invalid UUID')
        data,status=getjson(session,'https://api.inaturalist.org/v2/observations/'+u,{'fields':'id,uuid'})
        calls[status]+=1
        for o in (data or {}).get('results',[]):
            if str(o.get('uuid',''))!=u or not str(o.get('id','')).isdecimal():continue
            data2,status2=getjson(session,'https://api.inaturalist.org/v1/observations/'+str(o['id']))
            calls[status2]+=1
            for row in (data2 or {}).get('results',[]):register(row)
    states=Counter();ann=Counter();lic=Counter();decoded=[];canonical=set()
    for row in p.itertuples(index=False):
        o=index.get(row.observation_id)
        if not o:states['observation_not_resolved']+=1;continue
        photos={str(x.get('id')):x for x in (o.get('photos') or [])}
        for op in (o.get('observation_photos') or []):
            x=op.get('photo') or {}
            if x.get('id') is not None:photos[str(x['id'])]=x
        photo=photos.get(row.photo_id)
        if not photo:states['photo_membership_not_matched']+=1;continue
        if str((o.get('taxon') or {}).get('id',''))!=row.inat_taxon_id:
            states['taxon_changed_or_missing']+=1;continue
        if str(o.get('observed_on',''))[:10]!=row.observed_on[:10]:
            states['date_changed_or_missing']+=1;continue
        cid=str(o.get('id',''))
        if cid in canonical:states['canonical_observation_alias']+=1;continue
        canonical.add(cid)
        pos=any(str(a.get('controlled_attribute_id'))=='12' and str(a.get('controlled_value_id'))=='13' for a in o.get('annotations',[]) or [])
        ann['flowers_annotation_present' if pos else 'no_positive_annotation_seen']+=1
        license=(photo.get('license_code') or '').lower()
        lic[license if license in LICENSES else 'missing_or_other']+=1
        if license not in LICENSES:states['open_license_not_verified']+=1;continue
        url=safe_medium(photo.get('url') or '',row.photo_id)
        if not url:states['provider_url_unverified']+=1;continue
        status,info=image_access(session,url,row.photo_id)
        states[status]+=1
        if info:decoded.append(info)
    guard(sum(states.values())==143,'Incomplete audit')
    receipt={'status':'complete_access_audit','frozen_photo_count':143,'photo_id_set_sha256':ID_SHA,'focal_count':47,
      'api_call_counts':dict(calls),'terminal_counts':dict(states),'annotation_counts_after_identity_gate':dict(ann),
      'license_counts_after_identity_gate':dict(lic),'decoded_images':len(decoded),'distinct_decoded_payload_hashes':len({a['sha256'] for a in decoded}),
      'decoded_total_bytes':sum(a['size'] for a in decoded),'independent_botanical_labels':0,
      'photo_pixels_or_individual_identifiers_exported':False,'scope':'current metadata + medium provider image access only; missing annotation not nonflowering'}
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(json.dumps(receipt,sort_keys=True),flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    a.out.mkdir(exist_ok=False)
    q=reconstruct(a.source)
    print('Frozen source reconstruction passed: 143 photos, 47 focal records',flush=True)
    audit(q,a.out)
if __name__=='__main__':main()
