"""Verify identical historical blocks for pairs of positive finite warming spectra."""
import json
from fractions import Fraction as F
from pathlib import Path
from check import basis,ranges


def log_bounds(x):
    """Rational endpoints for ln(x) on [1,2] using the atanh series."""
    assert 1<=x<=2
    t=(x-1)/(x+1)
    terms=32
    partial=2*sum(t**(2*j+1)/(2*j+1) for j in range(terms))
    remainder=2*t**(2*terms+1)/((2*terms+1)*(1-t*t))
    return partial,partial+remainder


def offset_cost(z):
    n=0;y=z
    while y<1:
        y*=2;n+=1
    _,ln2_hi=log_bounds(F(2))
    lower,_=log_bounds(y)
    return (n*ln2_hi-lower-(1-z))/(1-z)**2


def check_shared(y, example, same_eq):
    lo,hi=ranges('finite')[2:]
    a=F(example['intercept'])
    pairs=[[(F(z),F(w)) for z,w in spec] for spec in example['spectra']]
    prefixes=[]; endpoints=[]; equilibrium=[]; offsets=[]
    for measure in pairs:
        assert all(lo<=z<=hi and w>0 for z,w in measure)
        def at(j):return a+sum(w*basis(j,z) for z,w in measure)
        values=[at(j) for j in range(6)]
        assert all(abs(p-t)<=F('0.10') for p,t in zip(values,y))
        prefixes.append(values)
        equilibrium.append(a+sum(w/(1-z) for z,w in measure))
        endpoints.append((at(38)+at(39))/2)
        # Implies a nonnegative initial jump under continuous step forcing.
        offsets.append(a-sum(w*offset_cost(z) for z,w in measure))
        assert offsets[-1]>=0
    assert prefixes[0]==prefixes[1]
    if same_eq:assert equilibrium[0]==equilibrium[1]<=2*y[-1]
    assert endpoints[1]>endpoints[0]
    return {
        'first_six':list(map(float,prefixes[0])), 'lower_target':float(endpoints[0]),
        'upper_target':float(endpoints[1]), 'gap':float(endpoints[1]-endpoints[0]),
        'equilibrium':list(map(float,equilibrium)), 'initial_jumps_at_least':list(map(float,offsets))}


if __name__=='__main__':
    rows=json.loads(Path(__file__).with_name('shared.json').read_text())
    for model,item in rows.items():
        for key in ['different_equilibria','same_equilibrium']:
            result=check_shared(list(map(F,item['first_six'])),item[key],key=='same_equilibrium')
            print(model,key,*(f'{result[k]:.5f}' for k in ['lower_target','upper_target','gap']),
                  'equilibria',*(f'{v:.4f}' for v in result['equilibrium']))
