"""Rebuild released counts from all 655,981,200 source shots using a physical-coordinate graph."""
import argparse
from collections import deque
import gzip
import hashlib
from itertools import pairwise
import json
from pathlib import Path

import numpy as np
from read_frame import read_frame

HERE=Path(__file__).resolve().parent
GRID=[[0,10,20,30],[2,12,22,32],[4,14,24,34]]
ROUTE=[7,13,19,23,27]
EDGES=sorted(((a+b)//2,a,b) for line in GRID+list(zip(*GRID)) for a,b in pairwise(line))
assert [s for s,_,_ in EDGES]==list(range(1,35,2))


def categories():
    """Test reachability by flood fill, irrespective of which original links survived."""
    out=np.zeros(1<<17,dtype=np.uint8)
    for w in range(len(out)):
        incident={v:[] for line in GRID for v in line}
        occupied=set()
        for j,(s,a,b) in enumerate(EDGES):
            if (w>>j)&1:
                incident[a].append(b);incident[b].append(a);occupied.add(s)
        seen={2};queue=deque(seen)
        while queue:
            for v in incident[queue.popleft()]:
                if v not in seen:
                    seen.add(v);queue.append(v)
        out[w]=int(32 in seen)+2*int(all(q in occupied for q in ROUTE))+4*(len(incident[14])%2)+8*(len(incident[10])%2)
    return out


def tally(words, event):
    # Each raw byte contains four link bits in its odd slots.
    byte_lookup=np.array([sum(((value>>(2*j+1))&1)<<j for j in range(4)) for value in range(256)],dtype=np.uint32)
    flag_bits=sum(1<<q for q in range(0,35,2))
    assert len(words)==18221700 and words.dtype.kind in 'iu'
    out=[]
    for block in np.split(words,30):
        total=np.zeros(32,dtype=np.int64)
        for i in range(0,len(block),1<<17):
            w=block[i:i+(1<<17)];assert w.min()>=0 and w.max()<1<<35
            idx=np.zeros(len(w),np.uint32)
            for byte in range(5):
                idx |= byte_lookup[(w>>(8*byte))&255]<<(4*byte)
            codes=event[idx]+16*((w&flag_bits)==0)
            total+=np.bincount(codes,minlength=32)
        out.append(np.stack((total[16:]+total[:16],total[16:])))
    return np.stack(out)


def main(root):
    with gzip.open(HERE/'counts.json.gz','rt',encoding='utf8') as f: records=json.load(f)
    index={(r['arm'],r['coupling'],r['he']):r for r in records};assert len(index)==36
    manifest=json.loads((HERE/'source.json').read_text(encoding='utf8'))
    event=categories()
    for file in manifest:
        path=root/file['name']
        with path.open('rb') as f:
            assert hashlib.file_digest(f,'sha256').hexdigest()==file['sha256']
        frame=read_frame(path)
        if file['name']=='fig5d_results.pkl':
            for _,row in frame.iterrows():
                for field,reported in zip(row['he'],row['results']):
                    assert index['wala+string',row['lambda'],field]['published_A1']==reported
            continue
        assert len(frame)==12
        for row in frame.to_dict('records'):
            assert list(row['qubit_order'])==list(range(35))
            key=(row['initial_state'],row['lambda'],row['he'])
            actual=tally(row['results'],event)
            assert np.array_equal(actual,np.array(index[key]['blocks']))
        print(file['name'],'all 12 rows match',flush=True)
    print('Every source SHA-256, published A1 value and block count matched.')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('raw_dir',type=Path)
    main(ap.parse_args().raw_dir)
