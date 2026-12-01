"""Independent vectorized replay of the LiH measurement-setting proof over every orbital order."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import time
import numpy as np
from occupation import conjugate
from orbits import UP,PAIR, action_on_source,expected_keys

HERE=Path(__file__).resolve().parent
SHA_SUPPORT="3f8297cca8a8c23bdf0aa27645233f60ec2bdd5140e0681d5682292bf448546b"
SHA_WITNESSES="e9a7fa49f3d3f1f2180086f2fd9fa86750fdfe76303eaac0b30f9e31aaf5fa92"
UPPER_ORDER=(0,1,4,3,2,5,6,7,10,9,8,11)
PAIR_I,PAIR_J=np.triu_indices(100,1)

def ensure(condition,message):
    if not condition:raise ValueError(message)

def lex_key(key):
    both=key.translate(UP).translate(PAIR)
    four=(key,key.translate(UP),key.translate(PAIR),both)
    return min(*four,*(item[::-1] for item in four))

def expand_types(patterns):
    order=np.empty(patterns.shape,dtype=np.intp)
    for symbol,labels in enumerate(([0,1,2,5],[6,7,8,11])):
        match=patterns==symbol
        occurrences=np.cumsum(match,axis=1)-1
        order[match]=np.take(labels,occurrences[match])
    for symbol,label in zip((2,3,4,5),(3,4,9,10)):
        order[patterns==symbol]=label
    return order

def source_matrices(words):
    letters=np.array([list(w) for w in words])
    x=np.isin(letters,["X","Y"]).astype(np.uint8)
    z=np.isin(letters,["Z","Y"]).astype(np.uint8)
    # Remove all JW prefixes from the Pauli Z bits in source mode order.
    bare=z^((np.cumsum(x[:,::-1],axis=1)[:,::-1]-x)&1).astype(np.uint8)
    return x,bare

def check_block(ids,packed,width,x,bare,patterns):
    chosen=np.unpackbits(np.asarray(packed,dtype=np.uint8),axis=1,bitorder="little")
    ensure(np.all(chosen.sum(axis=1)==100) and not chosen[:,width:].any(),"invalid cardinality or padding")
    ix=np.nonzero(chosen[:,:width])[1].reshape(len(ids),100)
    order=expand_types(patterns[ids])
    xf=np.take_along_axis(x[ix],order[:,None,:],axis=2)
    zf=np.take_along_axis(bare[ix],order[:,None,:],axis=2)
    # Restore each later X/Y endpoint's JW prefix in the new order.
    zf^=((np.cumsum(xf[:,:,::-1],axis=2)[:,:,::-1]-xf)&1).astype(np.uint8)
    powers=(1<<np.arange(12)).astype(np.uint16)
    X=(xf*powers).sum(axis=2,dtype=np.uint16)
    Z=(zf*powers).sum(axis=2,dtype=np.uint16)
    mismatch=(X[:,PAIR_I]&Z[:,PAIR_J])^(Z[:,PAIR_I]&X[:,PAIR_J])
    if not np.all(mismatch):
        row,pair=np.argwhere(mismatch==0)[0]
        raise ValueError(f"compatible pair at orbit {ids[row]}, selected pair {pair}")

def parse_records(payload,count):
    rows={0:[],1:[]}; ids={0:[],1:[]}
    widths=(36,79)
    cursor=0
    for i in range(count):
        ensure(cursor<len(payload),"truncated witness file")
        tag=payload[cursor];cursor+=1
        ensure(tag in (0,1),"bad record tag")
        end=cursor+widths[tag]
        ensure(end<=len(payload),"partial witness mask")
        rows[tag].append(np.frombuffer(payload[cursor:end],dtype=np.uint8))
        ids[tag].append(i);cursor=end
    ensure(cursor==len(payload),"trailing bytes")
    return rows,ids

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",type=Path,default=HERE.parents[2]/"inputs"/"LiHJW.txt")
    parser.add_argument("--certificate",type=Path,default=HERE.parent/"cliques.bin.gz")
    parser.add_argument("--upper",type=Path,default=HERE.parents[1]/"settings.json")
    parser.add_argument("--smoke",action="store_true",help="check 16 evenly spaced records of each type")
    parser.add_argument("--self-test",action="store_true",help="also test corruption rejection")
    opt=parser.parse_args()
    began=time.perf_counter()
    words=opt.source.read_text(encoding="ascii").splitlines()
    ensure(hashlib.sha256(("\n".join(words)+"\n").encode()).hexdigest()==SHA_SUPPORT,"LiH source mismatch")
    bases=json.loads(opt.upper.read_text())
    ensure(len(set(bases))==100 and len(bases)==100 and all(len(b)==12 and set(b)<=set("XYZ") for b in bases),
           "invalid upper settings")
    for w in words:
        _,shifted=conjugate(w,UPPER_ORDER)
        ensure(any(all(x=="I" or x==y for x,y in zip(shifted,b)) for b in bases),f"upper cover misses {w}")
    group=action_on_source(words)
    keys,stats=expected_keys()
    ensure((group["burnside_label_orbits"],group["burnside_self_reverse"],group["burnside_orbits"])==
           (stats["label_orbits"],stats["self_reverse"],len(keys))==(207900,1140,104520),
           "two independent quotient counts disagree")
    canonical=sorted(map(lex_key,keys))
    ensure(len(set(canonical))==len(canonical),"canonical key collision")
    patterns=np.frombuffer(b"".join(canonical),dtype=np.uint8).reshape(-1,12)
    raw=gzip.decompress(opt.certificate.read_bytes())
    ensure(hashlib.sha256(raw).hexdigest()==SHA_WITNESSES,"witness payload checksum mismatch")
    rows,ids=parse_records(raw,len(keys))
    ensure((len(rows[0]),len(rows[1]))==(104449,71),"unexpected witness type counts")
    checked=0
    for tag in (0,1):
        available=[w for w in words if w.count("X")+w.count("Y")==4] if not tag else [w for w in words if w!="I"*12]
        x,bare=source_matrices(available)
        selected=np.arange(len(rows[tag]))
        if opt.smoke:
            selected=np.linspace(0,len(selected)-1,16,dtype=int)
        for j in range(0,len(selected),256):
            idx=selected[j:j+256]
            check_block(np.array([ids[tag][k] for k in idx]),[rows[tag][k] for k in idx],
                        len(available),x,bare,patterns)
            checked+=len(idx)
        if opt.self_test:
            corrupted=rows[tag][0].copy();corrupted[0]^=1
            try:check_block(np.array([ids[tag][0]]),[corrupted],len(available),x,bare,patterns)
            except ValueError as e:
                ensure("cardinality" in str(e),"wrong corrupted-witness failure")
            else:raise RuntimeError("corrupted mask accepted")
            invalid=np.zeros_like(corrupted);invalid[:12]=255;invalid[12]=15
            try:check_block(np.array([ids[tag][0]]),[invalid],len(available),x,bare,patterns)
            except ValueError as e:
                ensure("compatible pair" in str(e),"wrong invalid-clique failure")
            else:raise RuntimeError("incompatible-clique control was unexpectedly accepted")
    print(json.dumps(dict(mode="sample" if opt.smoke else "complete",orders=479001600,group=group,
          representatives_checked=checked,conflicting_pairs_checked=checked*4950,
          upper_settings=len(bases),seconds=round(time.perf_counter()-began,3)),indent=2))

if __name__=="__main__":main()
