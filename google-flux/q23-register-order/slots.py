"""Independent fixed-slot test. Only the physical attachment order can move in the tested family."""
from pathlib import Path
import argparse,hashlib,json
import numpy as np
from read_frame import read_frame

def stream_stat(w, order, q):
    positions={label:i for i,label in enumerate(order)}
    flags=sum(1<<positions[k] for k in range(0,35,2))
    an=positions['a'];site=positions[q]; eligible=(w&flags)==0
    selected=w[eligible]
    if not len(selected):return None,0
    same=(((selected>>an)^(selected>>site))&1)==0
    return float(2*same.mean()-1),len(selected)

def evaluate(path,ref):
    df=read_frame(path);q=int(df.qubit.iloc[0]);h=float(df.he.iloc[0])
    ord0=list(df.iloc[0].qubit_order);official_slot=ord0.index('a')
    physical=[i for i in ord0 if i!='a'];assert physical==list(range(35))
    reorder=lambda s: physical[:s]+['a']+physical[s:]
    initial=df.iloc[0].results;first,second=np.split(initial,2)
    candidates={}
    for slot in range(36):
        possible=reorder(slot)
        z,n=stream_stat(first,possible,q)
        zi,ni=stream_stat(second,possible,q)
        candidates[slot]=dict(real_zz=z,imag_zz=zi,real_accepted=n,imag_accepted=ni)
    chosen=25 if q==23 else official_slot
    rows=[]
    for r in df.itertuples(index=False):
        refs=ref[(ref['he']==h)&(ref.step==r.steps)]
        if not len(refs):continue
        z=refs.iloc[0]
        reference=float(z.ZZ[list(z.qubit_index).index(q)])
        trace={}
        for slot in sorted({official_slot,chosen}):
            zz=np.mean([stream_stat(w,reorder(slot),q)[0] for w in np.split(r.results,30)[:15]])
            trace[slot]=float(zz)
        rows.append(dict(step=int(r.steps),reference=reference,estimate=trace))
    rmse={s:float(np.sqrt(np.mean([(r['estimate'][s]-r['reference'])**2 for r in rows[1:]]))) for s in (official_slot,chosen)} if rows else {}
    output={'member':path.name,'he':h,'qubit':q,'declared_slot':official_slot,'test_slot':chosen,
      'sha256':hashlib.file_digest(path.open('rb'),'sha256').hexdigest(),'first_raw_row_le_i8_sha256':hashlib.sha256(initial.astype('<i8',copy=False).tobytes()).hexdigest(),'initial':candidates,'nonzero_rmse':rmse,'rows':rows}
    print(path.name,official_slot,chosen,rmse,candidates[official_slot],candidates[chosen],flush=True)
    return output

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('processed',type=Path);parser.add_argument('member',nargs='+',type=Path);parser.add_argument('--output',type=Path)
    args=parser.parse_args(); ref=read_frame(args.processed)
    results=[evaluate(p,ref) for p in args.member]
    if args.output:args.output.write_text(json.dumps(results,indent=2)+'\n',encoding='utf8')
