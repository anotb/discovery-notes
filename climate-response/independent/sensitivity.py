"""Exact upper bound for the missing finite-timescale forecast at ±0.05 K."""
from fractions import Fraction as F
import json
from pathlib import Path
from check import positive, ranges


def check():
    archive=json.loads(Path(__file__).with_name('certificates.json').read_text())
    observed=list(map(F,archive['ECHAM5MPIOM']['first_six']))
    # Coefficients of an upper bound on the mean of 25-year blocks 22 and 23.
    c=list(map(F,['-65554797/250000000','1695304573/1000000000',
                  '0','-2216632403/200000000','0','1065007663/100000000']))
    assert sum(c)==1
    difference=[sum(c[j+1:])-(F(j<22)+F(j<23))/2 for j in range(23)]
    left,right,_,_=ranges('finite')
    assert positive(difference,left,right)
    upper=sum(w*v for w,v in zip(c,observed))+sum(map(abs,c))/20
    assert upper==F('9.2746390091236')
    had=list(map(F,archive['HadCM3L']['first_six']))
    curvature=had[1]+had[3]-2*had[2]
    assert curvature>4*F('.05')
    print('ECHAM5MPIOM years 551–600 upper:',float(upper),'K')
    print('HadCM3L historical block means 2,3,4 have positive second difference:',
          float(curvature),'K, above a maximum tolerance adjustment of 0.20 K.')


if __name__=='__main__':check()
