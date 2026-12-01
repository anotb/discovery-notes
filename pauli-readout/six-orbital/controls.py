"""Check a symmetry-breaking counterexample and the Bravyi et al. molecular integrals."""
from collections import defaultdict
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
import gzip,json
from verify import twice_target,states

here=Path(__file__).resolve().parent
bases=json.loads((here/"settings.json").read_bytes())
pair=(197,216);flip=pair[0]^pair[1]
truth=twice_target(("v",0,3,2,4))
assert truth[pair]==2
for b in bases[:11]:
    active=[b[j] for j in range(12) if flip>>j&1]
    # If a flipped site is measured in Z, its projector has a zero off-diagonal
    # element. An odd number of Ys gives a purely imaginary transition.
    assert "Z" in active or active.count("Y")%2
print("The original eleven settings give identical probabilities for the plus/minus superpositions of determinants 197 and 216, whose unit (03|24) energies differ by 2.")

source=here.parent/"inputs/LiHJW.txt";words=source.read_text().splitlines()
coeffs=json.loads(gzip.decompress((here.parent/"spin-sector/energy/universal/coefficients.json.gz").read_bytes()))
original="".join(w+"\n"+c+"\n" for w,c in zip(words,coeffs))
assert sha256(original.encode()).hexdigest()=="204345ef1549387b51675825541d565e740d210029f0ae105f84c5ce210138b7"
native=json.loads(gzip.decompress((here/"lih-integrals.json.gz").read_bytes()))
pairs=list(combinations_with_replacement(range(6),2))
keys=[("h",*a) for a in pairs]+[("v",*a,*b) for a,b in combinations_with_replacement(pairs,2)]
g=defaultdict(float);q=defaultdict(float);sector=set(states)
for key,weight in zip(keys,native["values_hex"],strict=True):
    c=float.fromhex(weight)
    if c:
        for st,n in twice_target(key).items():g[st]+=n*c/2
for w,coeff in zip(words,coeffs):
    x=sum(1<<i for i,a in enumerate(w) if a in "XY");z=sum(1<<i for i,a in enumerate(w) if a in "YZ")
    assert w.count("Y")%2==0
    for s in states:
        if (s^x) in sector:q[s,s^x]+=float(coeff)*(-1)**((s&z).bit_count()+w.count("Y")//2)
max_abs=max(abs(g[k]-q[k]) for k in set(g)|set(q))
assert max_abs<1e-12
print(f"Archived LiH integral matrices versus archived LiH Pauli coefficients: max error {max_abs:.3g} hartree across the full (2,2) sector.")
