"""Download selected archive members into the specified directory and verify both digests."""
import argparse
import hashlib
import json
from pathlib import Path
import struct
from urllib.request import Request, urlopen
import zlib

HERE=Path(__file__).resolve().parent
sources=json.loads((HERE/'sources.json').read_bytes())


def fetch(dest,name):
    source=sources[name]
    start=source['offset']
    stop=start+source['bytes_compressed']+1024
    request=Request(source['url'],headers={'Range':f'bytes={start}-{stop-1}','Accept-Encoding':'identity'})
    dest.mkdir(parents=True,exist_ok=True)
    temp=dest/(name+'.partial')
    sha=hashlib.sha256()
    crc=0
    with urlopen(request,timeout=120) as r,temp.open('wb') as out:
        assert r.status==206 and r.headers['Content-Range'].startswith(f'bytes {start}-{stop-1}/')
        header=r.read(30)
        assert header[:4]==b'PK\x03\x04' and struct.unpack_from('<H',header,8)[0]==8
        n,x=struct.unpack_from('<HH',header,26)
        assert r.read(n).decode()==name
        r.read(x)
        dec=zlib.decompressobj(-15)
        remaining=source['bytes_compressed']
        while remaining:
            chunk=r.read(min(remaining,1<<20))
            assert chunk
            remaining-=len(chunk)
            data=dec.decompress(chunk);out.write(data);sha.update(data);crc=zlib.crc32(data,crc)
            assert out.tell()<=source['bytes']
        assert dec.eof and out.tell()==source['bytes']
    assert sha.hexdigest()==source['sha256'] and f'{crc:08x}'==source['crc32']
    temp.replace(dest/name)
    print(name,'verified')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Requires standard Python assertion checks.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path)
    p.add_argument('members',nargs='+',choices=sorted(sources))
    args=p.parse_args()
    for member in args.members:fetch(args.directory,member)
