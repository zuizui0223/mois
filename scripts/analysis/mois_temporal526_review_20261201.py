#!/usr/bin/env python3
"""Rebuild frozen near-date cohorts and a source-only far-date acquisition envelope.
The private reviewed analysis cohort is not encoded in this public script.
Only encrypted private image payloads and aggregate receipts may leave the runner.
No new flower-stage or colour labels, no selection test.
"""
import argparse,hashlib,io,json,re,time,zipfile,os
from cryptography.hazmat.primitives import hashes,serialization
from cryptography.hazmat.primitives.asymmetric import padding
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from collections import Counter
from pathlib import Path
from urllib.parse import urlsplit,urlunsplit
import numpy as np,pandas as pd
from pyproj import Transformer
from sklearn.neighbors import BallTree
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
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
PRIOR143_SHA='8ebafc9796cd9ad16b6901b0ef42216f99a4052ae999c70d38b8f3d60a18ee07'
PRIOR_SHA='f4a28b8f118999cbb7227c5c370176fbf55842ff1f5d645f16a5bffeb7f4c2dd'
ALL10_SHA='e14015a5896ba8695dfb5f30d38977b164bd77abdbc6f9d79187c7f3c0501dbe'
REMOTE_SHA='c07b57e34bfc55f40c81d1041626e567850a0dec35d077a6ca25c925a2b360cd'
REMOTE_MISSING_SHA='5eba5f866caf914dadb285e40df0a1894af6158fc0382492e0c14b56d5dd4654'
PREVIOUS_UNION_SHA='a9e720e92c7805a2b3cabd02fd9ca56df8412e92ac309285738c7bcfd3755560'
TIER1_SHA='053e0d2468f77fc6991e64b45117cf5539d268be03e4f8370572f1fd9803824e'
TIER2_SHA='3c9ec3d4e3d9c8cf9fb8a6191bf81b09ca19321a9e65f5f1136055f9f002d3ac'
ID_SHA='1e0784ec24ce629457f767f60e087fca6b142906d740167a8544604279dbe7dd'
N_NEW=526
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
    focal={1:set(),5:set(),10:set()};pool={1:set(),5:set(),10:set()};donors10={}
    for year,t in q.groupby('year',sort=True):
        r=np.deg2rad(t[['lat','lon']].to_numpy());tree=BallTree(r,metric='haversine')
        g=t.genus.to_numpy();sp=t.si.to_numpy();day=t.day.to_numpy();idx=t.index.to_numpy()
        for start in range(0,len(t),1000):
            inds,dist=tree.query_radius(r[start:start+1000],r=10/6371.0088,return_distance=True)
            for j,(ns,dd) in enumerate(zip(inds,dist),start=start):
                good=(g[ns]!=g[j])&(np.abs(day[ns]-day[j])<=7)
                for radius in (1,5,10):
                    take=ns[good&(dd<=radius/6371.0088)]
                    if len(np.unique(sp[take]))>=10:
                        i=int(idx[j]);focal[radius].add(i);pool[radius].add(i);pool[radius].update(int(k) for k in idx[take])
                        if radius==10:donors10[i]=idx[take].astype(int)
    old143=q.loc[sorted(pool[1])].copy();prior=q.loc[sorted(pool[5])].copy();all10=q.loc[sorted(pool[10])].copy()
    def idhash(df):
        guard(df.photo_id.is_unique and df.observation_id.is_unique,'Duplicated source identities')
        return sha(('\n'.join(sorted(df.photo_id))+'\n').encode())
    guard(len(focal[1])==47 and len(old143)==143 and idhash(old143)==PRIOR143_SHA,'Original priority143 replay failed')
    guard(len(focal[5])==359 and len(prior)==767 and idhash(prior)==PRIOR_SHA,'Original 5km pool replay failed')
    guard(len(focal[10])==1225 and len(all10)==2277 and idhash(all10)==ALL10_SHA,'Original 10km pool replay failed')
    guard(pool[1]<=pool[5]<=pool[10],'Previously frozen pools not nested')
    # Source-only equivalent reconstruction of the previously frozen remote
    # cohort. Locally checked against exact private visual-support roster:
    # exclude points within 500km of the largest two 5km focal components.
    # No individual coordinates, IDs or private screen labels in repository.
    r=np.deg2rad(q[['lat','lon']].to_numpy())
    i=np.array(sorted(focal[5]),dtype=int)
    nn=BallTree(r[i],metric='haversine').query_radius(r[i],r=500/6371.0088)
    rr=np.repeat(np.arange(len(i)),[len(x) for x in nn]);cc=np.concatenate(nn)
    ncomp,lab=connected_components(csr_matrix((np.ones(len(cc),dtype=np.int8),(rr,cc)),shape=(len(i),len(i))),directed=False)
    sizes=np.bincount(lab)
    guard(ncomp==8 and sorted(sizes.tolist(),reverse=True)==[174,144,12,11,9,5,3,1],'Geographic component drift')
    anchors=i[np.isin(lab,np.argsort(-sizes,kind='stable')[:2])]
    j=np.array(sorted(focal[10]),dtype=int)
    far=BallTree(r[anchors],metric='haversine').query(r[j],k=1)[0][:,0]*6371.0088>500
    remote=j[far]
    guard(len(remote)==219 and q.loc[remote,'species'].nunique()==178,'Remote focal support changed')
    closure=set(map(int,remote))
    for k in remote:closure.update(map(int,donors10[int(k)]))
    remote_full=q.loc[sorted(closure)].copy()
    guard(len(remote_full)==434 and idhash(remote_full)==REMOTE_SHA,'Remote complete identity replay failed')
    guard(len(closure&pool[5])==78,'Existing pool overlap changed')
    remote_missing=remote_full[~remote_full.photo_id.isin(set(prior.photo_id))].copy()
    guard(len(remote_missing)==356 and idhash(remote_missing)==REMOTE_MISSING_SHA,'Original remote missing set changed')
    previous=pool[5]|closure
    prev=q.loc[sorted(previous)].copy()
    guard(len(prev)==1123 and idhash(prev)==PREVIOUS_UNION_SHA,'Previous review universe changed')
    # A deterministic SOURCE-ONLY acquisition envelope contains the
    # previously frozen private targets without exposing their identities.
    # It uses all original near-supported focal records, not visual labels.
    groups={}
    for yr,t in q.groupby('year',sort=True):
        ii=t.index.to_numpy();groups[int(yr)]=(ii,BallTree(r[ii],metric='haversine'))
    sp=q.si.to_numpy();g=q.genus.to_numpy();day=q.day.to_numpy();years=q.year.to_numpy()
    far={10:set(),5:set()}
    for radius,focus,expected in [(5,sorted(focal[5]),{10:150,5:269}),(10,remote.tolist(),{10:43,5:93})]:
        counts={10:0,5:0}
        for i in focus:
            yi,tree=groups[int(years[i])]
            nn=yi[tree.query_radius(r[i:i+1],r=radius/6371.0088)[0]]
            dt=np.abs(day[nn]-day[i])
            nn=nn[(g[nn]!=g[i])&(dt>=30)&(dt<=60)]
            n=len(np.unique(sp[nn]))
            for k in (10,5):
                if n>=k:
                    counts[k]+=1;far[k].update(map(int,nn))
        guard(counts==expected,'Far support changed')
    t1=far[10]-previous;tall=far[5]-previous;t2=tall-t1
    guard(t1<=tall and not tall&previous,'Acquisition envelope nesting failed')
    first=q.loc[sorted(t1)].copy();second=q.loc[sorted(t2)].copy()
    guard(len(first)==347 and idhash(first)==TIER1_SHA,'Primary envelope changed')
    guard(len(second)==179 and idhash(second)==TIER2_SHA,'Exploratory increment changed')
    first['acquisition_tier']=1;second['acquisition_tier']=2
    p=pd.concat([first,second],ignore_index=True).sort_values(['acquisition_tier','photo_id'])
    guard(len(p)==N_NEW and idhash(p)==ID_SHA,'Acquisition envelope changed; STOP before network')
    guard(not set(p.photo_id)&set(prev.photo_id),'Previous photo overlap')
    return p,set(prev.observation_id)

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

def audit(p,out,prior_obs):
    session=requests.Session();session.headers['User-Agent']=UA
    num=sorted(p.loc[p.observation_id.str.isdecimal(),'observation_id'])
    uu=sorted(p.loc[~p.observation_id.str.isdecimal(),'observation_id'])
    guard(len(num)==475 and len(uu)==51,'ID namespace drift')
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
        if {cid,str(o.get('uuid',''))}&prior_obs:states['alias_of_previous_1123_observation']+=1;continue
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
    guard(sum(states.values())==N_NEW,'Incomplete audit')
    receipt={'status':'complete_access_audit','frozen_photo_count':N_NEW,'photo_id_set_sha256':ID_SHA,'acquisition_envelope_count':526,'primary_envelope_count':347,'exploratory_increment_count':179,'primary_envelope_sha256':TIER1_SHA,'prior_pool_count':1123,'prior_pool_sha256':PREVIOUS_UNION_SHA,
      'api_call_counts':dict(calls),'terminal_counts':dict(states),'annotation_counts_after_identity_gate':dict(ann),
      'license_counts_after_identity_gate':dict(lic),'decoded_images':len(decoded),'distinct_decoded_payload_hashes':len({a['sha256'] for a in decoded}),
      'decoded_total_bytes':sum(a['size'] for a in decoded),'independent_botanical_labels':0,
      'plaintext_photo_pixels_or_individual_identifiers_exported':False,'scope':'current metadata + medium provider image access only; missing annotation not nonflowering'}
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(json.dumps(receipt,sort_keys=True),flush=True)

PUBLIC_PEM="-----BEGIN PUBLIC KEY-----\nMIIBojANBgkqhkiG9w0BAQEFAAOCAY8AMIIBigKCAYEAt3Th5gcOvnZNwha0x0cF\n9l5JQhRgE7cJiT6jFV0ZXbCmaFVAvTGMWlDsAJpoNufyD8SFNXkjv6pP8Gk24u/P\n9fvil/5YWMYBqc1Ml7qLfuzxBbrloz0XGlvnTcaO7hHvQ4a1uIvChndIgUMoVA8n\nspel+p1XU42FiyRm/UEcQCR9w7YsPEZLX+ShwytfnpHXdH28QAoVnRqe9lgxuOv1\nibfGEyJTsRsHNP1U3BLSWV47GQzX/MSaSUfFIBGkdXCcHfcMiLuhk1xJDpvVql5p\npx0IUtNl5BLuxuSQL7IxNY16YiS0uVHuMG/v1WkPwdeppn9S8xssU4wc5Orsrhez\nn2ZjcyALtJBkZ+e9apH3LMrtRGEBi/cu9wPPL9BfP1KtDzBOLS1N5WLEMcAVGB01\nJUZYKVBslBysYI+2pDGcjU8U4Mx35dKhT1xF3bO2yUh+Z8NF/0u5ukkzBnS0mm1F\nulektfsiURsTxTKYcoGupjIdGyvXE2E1v9mFqpy5dxFdAgMBAAE=\n-----END PUBLIC KEY-----\n".encode()
PUBLIC_SHA='2d3b5f08ae143770100291a6209673abf6effb7d1b1737fd299bd326d17e82ae'
SCHEMA='mois_temporal526_private_image_transfer_v1'
# In-memory capture only; no raw replies or images written to disk.
META={}; CAPTURED={}
_original_getjson=getjson
def record_json(session,url,params=None):
    data,status=_original_getjson(session,url,params)
    for obs in (data or {}).get('results',[]):
        pos=any(str(a.get('controlled_attribute_id'))=='12' and str(a.get('controlled_value_id'))=='13' for a in obs.get('annotations',[]) or [])
        photos=list(obs.get('photos') or [])+[a.get('photo') or {} for a in obs.get('observation_photos') or []]
        for photo in photos:
            pid=str(photo.get('id',''))
            if pid.isdecimal():
                META[pid]={'license':(photo.get('license_code') or '').lower(),'attribution':photo.get('attribution') or '',
                           'flowers_annotation_present':pos,'canonical_observation_id':str(obs.get('id','')),'canonical_observation_uuid':str(obs.get('uuid',''))}
    return data,status
def capture_image(session,url,photo):
    time.sleep(.8)
    try:
        with session.get(url,stream=True,timeout=(10,30),allow_redirects=False) as r:
            if r.status_code!=200:return 'http_'+str(r.status_code),None
            raw=bytearray()
            for b in r.iter_content(65536):
                raw.extend(b)
                if len(raw)>8*1024*1024:return 'image_size_limit',None
        with Image.open(io.BytesIO(raw)) as im:im.verify()
        with Image.open(io.BytesIO(raw)) as im:
            im.load(); w,h=im.size; fmt=im.format
        if min(w,h)<1:return 'invalid_dimensions',None
        if fmt not in ('JPEG','PNG','WEBP'):return 'unsupported_format',None
        info={'sha256':sha(raw),'size':len(raw),'width':w,'height':h}
        if photo in CAPTURED:return 'duplicate_capture',None
        if META.get(photo,{}).get('license') not in LICENSES:return 'capture_metadata_unverified',None
        CAPTURED[photo]=(bytes(raw),dict(info,photo_id=photo,source_url=url,source_page='https://www.inaturalist.org/photos/'+photo,format=fmt,**META[photo]))
        return 'decoded',info
    except Exception as e:return type(e).__name__,None

def main():
    global getjson,image_access
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--encrypted',type=Path,required=True);a=p.parse_args()
    a.out.mkdir(exist_ok=False)
    guard(sha(PUBLIC_PEM)==PUBLIC_SHA,'Recipient public key changed')
    public=serialization.load_pem_public_key(PUBLIC_PEM);guard(public.key_size==3072,'Recipient key size mismatch')
    q,prior_obs=reconstruct(a.source)
    print('Source reconstruction passed: 1123 prior excluded, 347 primary envelope, 179 exploratory increment; 526 total',flush=True)
    getjson=record_json;image_access=capture_image
    audit(q,a.out,prior_obs)
    receipt=json.loads((a.out/'receipt.json').read_text())
    guard(len(CAPTURED)==receipt['decoded_images']>0,'No usable image or capture count mismatch')
    guard(set(CAPTURED)<=set(q.photo_id),'Unexpected captured photo identity')
    guard(sum(len(b) for b,_ in CAPTURED.values())<=256*1024*1024,'Transfer size limit')
    archive=io.BytesIO()
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_STORED) as z:
        manifest=[]
        for pid,(raw,row) in sorted(CAPTURED.items()):
            ext={'JPEG':'jpg','PNG':'png','WEBP':'webp'}[row['format']]
            member='images/'+pid+'.'+ext
            z.writestr(member,raw);manifest.append(dict(row,member=member))
        z.writestr('manifest.json',json.dumps({'schema':SCHEMA,'photo_id_set_sha256':ID_SHA,'primary_envelope_sha256':TIER1_SHA,'prior_pool_sha256':PREVIOUS_UNION_SHA,'records':manifest},sort_keys=True))
        z.writestr('access_receipt.json',(a.out/'receipt.json').read_bytes())
    aad=('MOIS temporal526 private transfer v1 '+ID_SHA+' '+PUBLIC_SHA).encode()
    key=AESGCM.generate_key(bit_length=256);nonce=os.urandom(12)
    cipher=AESGCM(key).encrypt(nonce,archive.getvalue(),aad)
    wrapped=public.encrypt(key,padding.OAEP(mgf=padding.MGF1(algorithm=hashes.SHA256()),algorithm=hashes.SHA256(),label=None))
    a.encrypted.mkdir()
    (a.encrypted/'payload.aesgcm').write_bytes(cipher)
    (a.encrypted/'wrapped_key.bin').write_bytes(wrapped)
    transport={'schema':SCHEMA,'recipient_public_key_sha256':PUBLIC_SHA,'source_photo_id_set_sha256':ID_SHA,'primary_envelope_sha256':TIER1_SHA,'prior_pool_sha256':PREVIOUS_UNION_SHA,'encrypted_image_count':len(CAPTURED),'payload_sha256':sha(cipher),'wrapped_key_sha256':sha(wrapped),'nonce_hex':nonce.hex(),'aad':aad.decode(),'plaintext_image_or_id_export':False,'independent_botanical_labels':0,'encryption':'RSA-OAEP-SHA256 (3072-bit) + AES-256-GCM'}
    (a.encrypted/'transport_receipt.json').write_text(json.dumps(transport,indent=2,sort_keys=True)+'\n')
    print('Encrypted transfer complete: '+str(len(CAPTURED))+' medium images; no botanical labels',flush=True)
if __name__=='__main__':main()
