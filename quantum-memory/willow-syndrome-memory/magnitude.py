"""Finite-sample bounds for the prespecified six-round superdense endpoint."""
from decimal import Decimal, localcontext
import json
from pathlib import Path

rows = [r for r in json.loads((Path(__file__).with_name('counts.json')).read_bytes())['runs']
        if r['study']=='superdense' and '6' in r['lags']]
D=Decimal
pairs=sum(r['shots']//2 for r in rows)
comparisons=sum(r['lags']['6']['n'] for r in rows)
B=2*max(r['lags']['6']['n']//r['shots'] for r in rows)

def log_e_value_floor(target, sign, j):
    # Sign-reflect the scores to check the upper endpoint by the same lower-tail test.
    m=D(sign)*target*D(comparisons)/D(pairs*B)
    b=D(1)/D(2**j)
    terms=[]
    for r in rows:
        v=r['lags']['6']
        count=D(r['shots']//2)
        s=D(sign*v['s'])/B
        q=D(v['q'])/(B*B)
        a=D(v['n']//r['shots'])/B
        radius=b*max(D(0),a+m)
        assert radius<1
        terms.append(b*(s-count*m)-b*b*(q-2*m*s+count*m*m)/(2*(1-radius)))
    return sum(terms)

if __name__=='__main__':
    with localcontext() as context:
        context.prec=60
        # One-sided alpha=.025, weights 2^(-j-1) over all nonnegative integers j.
        j=2
        threshold=D(40*2**(j+1)).ln()
        for target,sign in [(D('0.000040'),1),(D('0.000115'),-1)]:
            observed=log_e_value_floor(target,sign,j)
            print('Excess per 10,000:', target*10000, 'log-e lower bound:', float(observed),
                  'required:', float(threshold))
            assert observed>threshold+D('0.01')
