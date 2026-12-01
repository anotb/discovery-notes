"""Read just the final validated wind-statistics CSV from each RVO monthly release."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import io
import json
import struct
import zipfile
import zlib

import requests

HERE=Path(__file__).resolve().parent
RAW=HERE/'rvo'
RAW.mkdir(exist_ok=True)
INDEX='https://offshorewind.rvo.nl/graphql'
QUERY='{entity(guid:"78f1a154-5b56-4ab0-a70f-d746a610179e"){... on Page{title description}}}'


def fetch(item):
    site,p=item
    u='https://offshorewind.rvo.nl'+p.replace('/files/view/','/file/download/')
    def chunk(request):
        r=requests.get(u,headers={'Range':'bytes='+request},stream=True,timeout=25)
        r.raise_for_status()
        assert r.status_code==206, (u,r.status_code)
        return r
    tail=chunk('-65536')
    start=int(tail.headers['Content-Range'].split()[1].split('-')[0])
    z=zipfile.ZipFile(io.BytesIO(tail.content))
    candidates=[x for x in z.infolist() if 'speeddirection' in x.filename.lower() and x.filename.lower().endswith('.csv')]
    if not candidates:
        return {'site':site,'url':u,'skipped':[(x.filename,x.compress_size) for x in z.infolist()]}
    output=[]
    for info in candidates:
        offset=info.header_offset+start
        assert info.compress_type==8
        rr=chunk(f'{offset}-{offset+info.compress_size+1000}')
        b=rr.content
        assert b[:4]==b'PK\x03\x04'
        a,c=struct.unpack_from('<HH',b,26)
        raw=zlib.decompress(b[30+a+c:30+a+c+info.compress_size],-15)
        assert zlib.crc32(raw)==info.CRC
        dest=RAW/(str(site)+'_'+Path(info.filename).name)
        dest.write_bytes(raw)
        output.append({'filename':dest.name,'sha256':hashlib.sha256(raw).hexdigest(),'compressed_bytes':info.compress_size})
    return {'site':site,'url':u,'output':output}


if __name__=='__main__':
    desc=requests.post(INDEX,json={'query':QUERY},timeout=20).json()['data']['entity']['description']
    groups=[desc.split('Metocean Campaign - Data Position 1')[1].split('Metocean Campaign. - Reports')[0],
            desc.split('Metocean Campaign. - Data Position 2')[1].split('\n\n')[0]]
    items=[(i,p) for i,g in enumerate(groups,1) for p in g.splitlines() if p.startswith('/files/') and p.lower().endswith('zip')]
    with ThreadPoolExecutor(2) as pool:
        records=list(pool.map(fetch,items))
    print('Files',len(items),'counts and skips',[(x['site'],[(a['filename'],a['compressed_bytes']) for a in x.get('output',[])],x.get('skipped',[])) for x in records])
    manifest=HERE/'rvo_manifest.json'
    if manifest.exists():
        if json.loads(manifest.read_text())!=records:
            raise ValueError('The RVO file inventory or contents changed. Compare with the frozen manifest before scoring.')
    else:
        manifest.write_text(json.dumps(records,indent=2)+'\n')
