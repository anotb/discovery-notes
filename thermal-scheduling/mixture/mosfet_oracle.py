"""Bound the best peak over all measurable unit-charge profiles on the 10 ms datasheet model."""
import argparse,json
from pathlib import Path
from flint import arb,ctx
from finite import rat,endpoint_heats


def dual_minimum_peak(modes, masses, subdivisions=16):
    # For all admissible currents, peak >= integral W(s) I(s)^2 ds,
    # where W aggregates the kernels for each chosen evaluation-time atom.
    n = len(masses)
    assert all(isinstance(m,int) and m >= 0 for m in masses) and masses[-1] > 0
    total = sum(masses)
    step = rat(1,n*subdivisions)
    cell_decay = [(-rate/n).exp() for rate,_ in modes]
    growth = [(rate*step).exp() for rate,_ in modes]
    carry = [arb(0) for _ in modes]
    integral = arb(0)
    for m in reversed(masses):
        # Immediately left of the right endpoint, add its atom to all later terms.
        right = [v+gain*rat(m,total) for v,(_,gain) in zip(carry,modes)]
        vals = [v*d for v,d in zip(right,cell_decay)]
        carry = vals.copy()
        for _ in range(subdivisions):
            w=sum(vals)
            slope=sum(x*rate for x,(rate,_) in zip(vals,modes))/w
            assert w > 0 and slope > 0
            # W is a positive sum of exponentials on this open interval.
            # Convexity of log W gives W(s+z) >= W(s)*exp(slope*z).
            integral += -(-slope*step).expm1()/(slope*w)
            vals=[v*g for v,g in zip(vals,growth)]
    return 1/integral


def check(witness, root=Path(__file__).resolve().parent):
    ctx.prec=110
    model=json.loads((root/'mosfet.json').read_text())
    cert=json.loads((root/'mosfet-oracle.json').read_text())
    scalar=json.loads(witness.read_text())['weights']
    assert cert['duration_ms']==10 and len(cert['weights'])==len(cert['dual'])
    rates=[rat(1,100)/arb(tau) for tau in model['time_constants_sec']]
    modes=[(rate,rate*arb(r)) for rate,r in zip(rates,model['resistance_K_per_W'])]
    lower=dual_minimum_peak(modes,cert['dual']).lower()
    upper=max(x.upper() for x in endpoint_heats(cert['weights'],modes))
    scalar_states=endpoint_heats(scalar,modes)
    witness_lo=max(x.lower() for x in scalar_states)
    witness_hi=max(x.upper() for x in scalar_states)
    ratio_lo=witness_lo/upper
    ratio_hi=witness_hi/lower
    assert lower > arb('0.04486848') and upper < arb('0.04486886') and lower < upper
    assert ratio_lo > arb('1.1137780') and ratio_hi < arb('1.1137871')
    l_bound, u_bound = rat(1103059, 10**6), rat(1103063, 10**6)
    d = (2/l_bound.sqrt()-2/u_bound.sqrt()).sqrt()
    norm = sum(g*h*(-(-(a+b)).expm1())/(a+b) for a, g in modes for b, h in modes).sqrt()
    exact_scalar_lo = l_bound*(witness_lo/u_bound-2*norm*d)/upper
    exact_scalar_hi = u_bound*(witness_hi/u_bound+2*norm*d)/lower
    print('Exact single-mode minimax / known-model optimum:', exact_scalar_lo, exact_scalar_hi)
    print('Known-model optimal peak enclosure:',lower,upper)
    print('Scalar witness / known-model optimum:',ratio_lo,ratio_hi)
    return lower,upper,ratio_lo,ratio_hi


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('witness',type=Path,nargs='?',default=Path(__file__).resolve().parents[1]/'upper'/'witness1024.json')
    check(parser.parse_args().witness)
