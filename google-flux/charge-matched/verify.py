# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=2.0", "scipy>=1.14"]
# ///
"""Verify the vertex-parity/length-matched route null by traversing six independent cycles."""
import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from math import sqrt
from pathlib import Path
from statistics import stdev,mean
import json
import sys

import numpy as np


HERE=Path(__file__).resolve().parent
DATA=HERE.parent/'data'
ATTACHMENTS=(2,32)  # physical vertex labels in the device geometry
ORIGINAL=(7,13,19,23,27)
N=1<<17


def grid():
    # Physical register lays vertices at the four even-valued short columns.
    columns=[(0,2,4),(10,12,14),(20,22,24),(30,32,34)]
    edges={}
    for col in columns:
        for a,b in zip(col,col[1:]):edges[(a+b)//2]=a,b
    for left,right in zip(columns,columns[1:]):
        for a,b in zip(left,right):edges[(a+b)//2]=a,b
    labels=sorted(edges)
    bit={e:1<<i for i,e in enumerate(labels)}
    cycles=[]
    for left,right in zip(columns,columns[1:]):
        for row in (0,1):
            ring=[left[row],right[row],right[row+1],left[row+1]]
            cycles.append(sum(bit[(a+b)//2] for a,b in zip(ring,ring[1:]+ring[:1])))
    orbit=[0]
    for generator in cycles:orbit.extend([o^generator for o in orbit])
    assert len(set(orbit))==64 and len(labels)==17
    adj=defaultdict(list)
    for e,(u,v) in edges.items():
        adj[u].append((v,bit[e]));adj[v].append((u,bit[e]))
    paths=[]
    def walk(site,seen,mask):
        if site==ATTACHMENTS[1]:
            paths.append(mask);return
        for other,edge in adj[site]:
            if other not in seen:walk(other,seen|{other},mask|edge)
    walk(ATTACHMENTS[0],{ATTACHMENTS[0]},0)
    return labels,edges,orbit,paths,sum(bit[e] for e in ORIGINAL),cycles


def tables():
    labels,edges,orbit,paths,original,cycles=grid()
    # Endpoint connectivity is a union over simple occupied paths. The second
    # implementation below uses disjoint sets without enumerating a path.
    connected=bytearray(any(m&p==p for p in paths) for m in range(N))
    init=bytearray(int(m&original==original) for m in range(N))
    ordered=[edges[e] for e in labels]
    degree_key=[(1<<u)|(1<<v) for u,v in ordered]
    charge_groups=defaultdict(lambda:[0,0,0])
    keylist=[]
    for mask in range(N):
        parents=list(range(35))
        def find(k):
            while parents[k]!=k:
                parents[k]=parents[parents[k]]
                k=parents[k]
            return k
        j=mask;charge=0
        while j:
            k=(j&-j).bit_length()-1
            u,v=ordered[k];parents[find(u)]=find(v)
            charge^=degree_key[k];j^=1<<k
        event=find(ATTACHMENTS[0])==find(ATTACHMENTS[1])
        assert event==connected[mask]
        key=charge,mask.bit_count()
        c=charge_groups[key];c[0]+=1;c[1]+=int(event);c[2]+=init[mask]
        keylist.append(key)
    size=bytearray(N); conn=bytearray(N); orig=bytearray(N)
    orbits=0;classes=0;ambiguous=0
    for representative in range(N):
        if size[representative]:continue
        orbits+=1
        groups=defaultdict(list)
        for dx in orbit:
            m=representative^dx;groups[m.bit_count()].append(m)
        for members in groups.values():
            classes+=1;n=len(members);g=sum(connected[m] for m in members);h=sum(init[m] for m in members)
            ambiguous+=0<g<n
            for m in members:
                assert not size[m] and charge_groups[keylist[m]]==[n,g,h]
                size[m],conn[m],orig[m]=n,g,h
    assert orbits==2048 and classes==len(charge_groups)
    return labels,connected,init,size,conn,orig,dict(plaquette_masks=cycles,paths=len(paths),cosets=orbits,
                   charge_length_classes=classes,ambiguous_any_path_classes=ambiguous,masks_checked=N)


def summarize(x):
    exact=sum(x,Fraction(0))/len(x)
    se=stdev([float(z) for z in x])/sqrt(len(x))
    # Two-sided P=.95, 29 df; NIST Student's t quantile.
    margin=2.045229642132703*se
    return dict(mean=float(exact),exact_mean=str(exact),compile_se=se,
                t95=[float(exact)-margin,float(exact)+margin])


def run(report=None):
    labels,connected,init,size,conn,orig,stats=tables()
    observed=np.frombuffer(connected,dtype=np.uint8);initial=np.frombuffer(init,dtype=np.uint8)
    den=np.frombuffer(size,dtype=np.uint8);num=np.frombuffer(conn,dtype=np.uint8);num0=np.frombuffer(orig,dtype=np.uint8)
    # For each random compilation, group integer weights by denominator and form
    # its expectation exactly. Randomizations are averaged with equal weight.
    results=[]
    for path in sorted(DATA.glob('*.batches.npz')):
        header=path.with_suffix('').with_suffix('.hist.json')
        meta=json.loads(header.read_text());assert meta['link_ids']==labels
        assert sha256(path.read_bytes()).hexdigest()==meta['batch_histogram_sha256']
        with np.load(path,allow_pickle=False) as z:
            ptr,indices,counts,shots=(z[key] for key in ['indptr','indices','counts','shots_after'])
            for row in meta['conditions']:
                blocks=[]
                for k in range(30):
                    idx=row['row']*30+k;lo,hi=ptr[idx:idx+2]
                    ids=indices[lo:hi];wt=counts[lo:hi].astype('int64')
                    total=int(wt.sum());assert total==shots[row['row'],k]
                    def null(f):
                        # at most millions of shots; each integer bin sum fits exactly in binary64.
                        weighted=np.bincount(den[ids],weights=wt*f[ids])
                        assert max(weighted,default=0)<2**53
                        return sum((Fraction(int(v),i*total) for i,v in enumerate(weighted) if v),Fraction())
                    actual=Fraction(int(wt@observed[ids]),total);base=null(num)
                    actual0=Fraction(int(wt@initial[ids]),total);base0=null(num0)
                    amb=Fraction(int(wt@((num[ids]>0)&(num[ids]<den[ids]))),total)
                    blocks.append([actual,base,actual-base,actual0,base0,actual0-base0,amb])
                names=['connected','matched','difference','original','expected_original','original_difference','ambiguous']
                results.append({'initial_state':row['initial_state'],'lambda':row['lambda'],'step':row['step'],
                                'summary':{n:summarize(list(vals)) for n,vals in zip(names,zip(*blocks))}})
    # Compare to the other implementation only after completing the independent
    # integer enumeration and all observed-histogram calculations.
    sys.path.insert(0,str(HERE.parent))
    from charge_matched import compute,conditional_tables
    from score import graph_events
    bits,events=graph_events()
    primary=conditional_tables(bits,events)
    assert stats['charge_length_classes']==primary['n_classes'] and stats['ambiguous_any_path_classes']==primary['ambiguous_classes']
    compiled=[r for p in sorted(DATA.glob('*.batches.npz')) for r in compute(p,primary,events)]
    ref={(r['initial_state'],r['lambda'],r['step']):r['summary'] for r in compiled}
    worst=0.0
    for r in results:
        other=ref[r['initial_state'],r['lambda'],r['step']]
        for n,v in r['summary'].items():
            z=other[n];worst=max(worst,abs(z['mean']-v['mean']),abs(z['se_across_compilations']-v['compile_se']),
                                 *(abs(a-b) for a,b in zip(z['t95'],v['t95'])))
    assert len(results)==60 and worst<2e-12
    end=[r for r in results if r['step']==9 and r['lambda']==0.5]
    out=dict(graph=stats,conditions=len(results),observable_types=7,maximum_external_delta=worst,endpoint=end)
    if report is not None:
        report.write_text(json.dumps(dict(**out,all_conditions=results),indent=2)+'\n',encoding='utf8')
    print(stats,'conditions',len(results),'max numeric delta',worst)
    for r in end:
        a=r['summary'];print(r['initial_state'],a['connected']['mean'],a['matched']['mean'],a['difference']['t95'])

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--report',type=Path,help='write exact means and across-compile intervals for all 60 conditions')
    run(ap.parse_args().report)
