"""Independent spectral certificates on a reproducible sample of normalized quintics.

The GPU search checks a rounded Fourier coefficient. Here an integer vector of
zero sum witnesses violation of a necessary positive-semidefinite inequality.
No trigonometric error bound or search-generated twiddle table enters the test.
"""

from collections import Counter
from itertools import product
import json
from pathlib import Path
import random

import numpy as np

from final_audit import ALLOWED,P,ROOT,linear_kernel_model_pool


def selection():
    rng=random.Random(20261201)
    ordinary=[(1,0,rng.randrange(P),rng.randrange(P),rng.randrange(P),1) for _ in range(6000)]
    zeros=[(1,0,rng.randrange(P),1,rng.randrange(P),0) for _ in range(600)]
    sparse=[(1,0,a,0,c,0) for a in (1,P-1) for c in range(P)]+[(1,0,0,0,c,0) for c in (0,1,P-1)]
    models=set(ordinary+zeros+sparse)
    return sorted(models)


def witness(row,freq):
    # Rounding cosine values supplies a candidate test vector, not a certificate
    # of spectral magnitude. The final integer quadratic form IS the certificate.
    p=len(row)
    for scale in (32,128,1024):
        q=np.rint(scale*np.cos(2*np.pi*freq*np.arange(p)/p)).astype(np.int64)
        weight=p*q-q.sum()
        assert weight.sum()==0
        y=np.correlate(np.r_[row,row[:-1]].astype(np.int64),weight,mode='valid')
        # Python integers cover even a pathological sign pattern or high scale.
        value=sum(int(v)**2 for v in y)-(3*p-1)*sum(int(v)**2 for v in weight)
        if value>0:return value
    return 0


def audit():
    known,_=linear_kernel_model_pool();models=selection()
    xx=np.arange(P);chi=np.full(P,-1,dtype=np.int8);chi[xx**2%P]=1;chi[0]=0
    totals=Counter();unresolved=[]
    for co in models:
        values=np.polyval(co,xx)%P
        word=chi[values]
        holes=np.flatnonzero(word==0)
        for signs in product((-1,1),repeat=len(holes)):
            totals['rows']+=1
            word[holes]=signs
            s=abs(int(word.sum()))
            if s not in ALLOWED:
                totals['wrong_row_sum']+=1;continue
            mask=sum((v==1)<<j for j,v in enumerate(signs))
            if (co,mask) in known:
                totals['predicted_linear_kernel_survivors']+=1;continue
            freq=1+int(np.argmax(abs(np.fft.rfft(word)[1:])))
            positive=witness(word,freq)
            if positive:
                totals['integer_quadratic_form_rejections']+=1
            else:
                unresolved.append([list(co),mask])
    out=dict(seed=20261201,normalized_models=len(models),counts=totals,
             unanticipated_rows_without_positive_witness=unresolved)
    (ROOT/'cpu_spectral_audit.json').write_text(json.dumps(out,indent=2)+'\n')
    return out


if __name__=='__main__':
    print(json.dumps(audit(),indent=2))
