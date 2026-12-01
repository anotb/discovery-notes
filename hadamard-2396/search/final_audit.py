"""Audit shard coverage, count all sign fillings analytically, and classify survivors."""

import argparse
from collections import Counter
from fractions import Fraction
import gzip
import hashlib
import json
from math import comb, isqrt
from pathlib import Path

ROOT=Path(__file__).resolve().parent
P=599
N=P*P+P+3
SHARD_SIZE=30
RESIDUES={i*i%P for i in range(1,P)}
ALLOWED={3,9,17,19,21,27,33,35,45}


def unsigned_model_count():
    """All normalized monic depressed quintic models."""
    return P**3+P*(P+2)+3


def independent_signed_count():
    # A filling is an arbitrary subset of distinct roots. For each k-set of roots,
    # monicity allows exactly p^(5-k) degree-five multiples of the root polynomial.
    monic=sum(comb(P,k)*P**(5-k) for k in range(6))
    assert monic%P==0
    depressed=monic//P
    # The only nontrivial scaling stabilizers outside x^5 have size 2.
    # Their representatives are x^5+a*x^3+c*x. Compute their field-root counts
    # via y=x^2; every nonzero square y supplies exactly two x roots.
    exceptional=[(a,c) for a in (1,-1) for c in range(P)]+[(0,1),(0,-1)]
    signed_exceptional=0
    for a,c in exceptional:
        r=1+2*sum((y*y+a*y+c)%P==0 for y in RESIDUES)
        signed_exceptional+=2**r
    rep=Fraction(depressed,P-1)+Fraction(signed_exceptional,2)+(1-Fraction(1,P-1))*2
    assert rep.denominator==1
    return dict(all_monic_sign_fillings=monic,depressed_sign_fillings=depressed,
                nontrivial_order_two_stabilizer_models=len(exceptional),
                their_total_sign_fillings=signed_exceptional,normalized_sign_fillings=rep.numerator)


def linear_kernel_model_pool():
    # f=(x−2t)(x²+tx+u)². With nonzero constant normalize −2tu²=1.
    # The u=0 and t=0 cases must be added in the search's d=0 normalization.
    half=pow(2,-1,P)
    pairs=[((-pow(2*u*u,-1,P))%P,u) for u in range(1,P)]
    pairs.extend([(0,0),(0,half),(0,-half),(next(t for t in range(1,P) if -2*t**3%P==1),0)])
    assert len(set(pairs))==P+3
    pool={}
    count=Counter()
    for t,u in pairs:
        coef=tuple(k%P for k in (1,0,2*u-3*t*t,-2*t*(t*t+u),u*u-4*t*t*u,-2*t*u*u))
        holes=[x for x in range(P) if (x-2*t)*(x*x+t*x+u)%P==0]
        signs=[1 if (x-2*t)%P in RESIDUES else -1 for x in range(P)]
        for mask in range(1<<len(holes)):
            word=list(signs)
            for j,x in enumerate(holes):
                word[x]=1 if mask>>j&1 else -1
            m=abs(sum(word)); count[m]+=1
            if m not in ALLOWED: continue
            # A completed linear-character row and this word differ only at the
            # at most two noncentral roots of x²+tx+u. Hence all nonzero Fourier
            # magnitudes are <=sqrt(p+1)+4, strictly below sqrt(3p−1) here.
            pool[coef,mask]=(m,word)
    assert set(count)=={1,3,5}
    return pool,dict(count)


def canonical_profile(word):
    # Use exact cyclic Hamming distance, independent of the rounded Fourier screen.
    bits=sum(1<<i for i,v in enumerate(word) if v<0)
    g=next(k for k in range(2,P) if all(pow(k,(P-1)//q,P)!=1 for q in (2,13,23)))
    mask=(1<<P)-1
    distances=[]
    for t in range(P//2):
        step=pow(g,t,P)
        b=((bits<<step)&mask)|(bits>>(P-step))
        distances.append((bits^b).bit_count())
    raw=b''.join(v.to_bytes(2,'little') for v in distances)
    double=raw*2
    return min(double[j:j+len(raw)] for j in range(0,len(raw),2))


def index_of(co):
    _,_,a,b,c,d=co
    if d:
        assert d==1
        return P*a+b
    if b:
        assert b==1
        return P*P+a
    if a:
        assert a in (1,P-1)
        return P*P+P+(a==P-1)
    assert c in (0,1,P-1)
    return N-1


def check_lower_degree_inputs():
    out={}
    for name,degree,expected_models,expected_words in [('cubic',3,602,1606),('quartic',4,360002,974802)]:
        intervals=[]; models=words=accepted=paley=0
        for path in (ROOT/'runs'/name).glob(f'p599-d{degree}-*.json'):
            d=json.loads(path.read_text())
            assert d['p']==P and d['degree']==degree and d.get('mode','four')=='four'
            intervals.append((d['first'],d['last']));models+=d['models']
            words+=d['counts']['completed_words'];accepted+=len(d['accepted'])
            paley+=sum(bool(v[3]) for v in d['accepted'])
            assert (d['counts'].get('row_sum_rejected',0)+d['counts'].get('certified_four_block_rejections',0)
                    +len(d['accepted'])==d['counts']['completed_words'])
        end=0
        for a,b in sorted(intervals):
            assert a==end and b>a
            end=b
        assert end==P+3 and (models,words)==(expected_models,expected_words)
        out[name]={'normalized_models':models,'signed_words':words,'general_individual_survivors':accepted,
                   'fixed_paley_partner_words':paley}
    return out


def audit(partial,manifest=None):
    started=set(); accepted=set(); eligible_sums=Counter();totals=Counter();digest=hashlib.sha256()
    classifications=hashlib.sha256()
    manifest_rows=[]
    for f in sorted((ROOT/'runs/quintic-paley').glob('p599-d5-paley-*.json')):
        written=f.read_bytes(); data=json.loads(written)
        digest.update(f.name.encode()+b'\x00'+hashlib.sha256(written).digest())
        start,end=data['first'],data['last']
        assert f.name==f'p599-d5-paley-{start}-{end}.json'
        assert 0<=start<N and start%SHARD_SIZE==0 and end==min(start+SHARD_SIZE,N) and start not in started
        assert data['p']==P and data['degree']==5 and data['mode']=='paley'
        expected=(end-start)*P-(P-3 if end==N else 0)
        assert data['models']==expected
        started.add(start)
        totals['models']+=expected
        for name,value in data['counts'].items(): totals[name]+=value
        hits=data['accepted']
        assert (data['counts'].get('row_sum_rejected',0)+data['counts'].get('certified_paley_rejections',0)
                +len(hits)==data['counts']['completed_words'])
        for co,mask,m,passing in hits:
            key=(tuple(co),mask)
            assert start<=index_of(co)<end and passing is True and key not in accepted
            accepted.add(key); eligible_sums[m]+=1
        fields=[start,end,expected,data['counts']['completed_words'],data['counts'].get('row_sum_rejected',0),
                data['counts'].get('certified_paley_rejections',0),sorted(hits)]
        content=json.dumps(fields,separators=(',',':')).encode('ascii')
        classifications.update(content+b'\n')
        manifest_rows.append([*fields[:6],len(hits),hashlib.sha256(content).hexdigest()])

    predicted,degenerate_sums=linear_kernel_model_pool()
    expected_pool={key for key in predicted if index_of(key[0])//SHARD_SIZE*SHARD_SIZE in started}
    extra=accepted-expected_pool;missing=expected_pool-accepted
    coverage_complete=started==set(range(0,N,SHARD_SIZE))
    signed=independent_signed_count()
    out=dict(coverage_complete=coverage_complete,shards=len(started),shard_digest=digest.hexdigest(),
             classification_sha256=classifications.hexdigest(),
             counts=totals,raw_quintic_survivors=len(accepted),distinct_quintic_surviving_models=len({co for co,ms in accepted}),
             observed_abs_sum_counts=eligible_sums,analytic_coverage=signed,
             normalized_linear_parity_kernel_models=P+3,all_sums_among_those_models=degenerate_sums,
             predicted_raw_linear_kernel_survivors_full=len(predicted),predicted_in_current_coverage=len(expected_pool),
             unexpected_survivors=len(extra),missing_predicted_survivors=len(missing))
    if not partial:
        assert coverage_complete and totals['models']==unsigned_model_count()
        assert totals['completed_words']==signed['normalized_sign_fillings']
        assert missing==set(), repr(sorted(missing)[:3])
        out['lower_degree_inputs']=check_lower_degree_inputs()
        live=ROOT/'job/progress.json'
        if live.exists():
            status=json.loads(live.read_text())
            assert status['status']=='exhausted' and status['eligible_rows']==len(accepted)
            assert status['row_sum_rejections']==totals['row_sum_rejected']
            assert status['spectral_rejections']==totals['certified_paley_rejections']
        if not extra:
            types={canonical_profile(w) for m,w in predicted.values()}
            out['unique_predicted_autocorrelation_types']=len(types)
            from paley_join import search
            ordinary=search(P,[ROOT/'runs/cubic',ROOT/'runs/quartic',ROOT/'runs/quintic-paley'])
            assert ordinary['eligible_types_by_abs_row_sum']=={3:len(types)}
            assert ordinary['solution'] is None and ordinary['relative_pairs_tested']==0
            out['final_relative_companion_pairs']=0
            out['arbitrary_fourth_row_squared_sum_required']=4*P-1-3**2-3**2
            assert isqrt(out['arbitrary_fourth_row_squared_sum_required'])**2!=out['arbitrary_fourth_row_squared_sum_required']
        (ROOT/'final_audit.json').write_text(json.dumps(out,indent=2)+'\n')
        if manifest:
            header='first\tlast\tmodels\tcompleted_rows\trow_sum_rejections\tspectral_rejections\tcandidates\tclassification_sha256\n'
            body=header+''.join('\t'.join(map(str,row))+'\n' for row in manifest_rows)
            manifest.write_bytes(gzip.compress(body.encode('ascii'),mtime=0))
    return out


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--partial',action='store_true',help='audit a snapshot of current complete shards')
    parser.add_argument('--manifest',type=Path,help='write a compressed machine-independent per-shard manifest')
    args=parser.parse_args()
    print(json.dumps(audit(args.partial,args.manifest),indent=2))
