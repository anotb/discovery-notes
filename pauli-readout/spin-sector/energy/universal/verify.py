"""Exact computational-basis audit and per-shot scoring using only the Python standard library."""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from math import lcm
from pathlib import Path
import argparse,gzip,json

HERE=Path(__file__).resolve().parent
STATES=[s for s in range(4096) if (s&63).bit_count()==2 and (s>>6).bit_count()==2]
INDEX={s:i for i,s in enumerate(STATES)}
def unpack(name):return json.loads(gzip.decompress((HERE/name).read_bytes()))
def require(value,reason):
    if not value:raise ValueError(reason)
def word_from(setting,mask):
    require(type(mask) is int and 0<=mask<4096,"invalid parity mask")
    return "".join(axis if (mask>>i)&1 else "I" for i,axis in enumerate(setting))
def shot_value(recipe,setting,outcome):
    """Contribution from one observed 12-bit outcome in this setting, with bit j=1 for eigenvalue -1."""
    require(type(outcome) is int and 0<=outcome<4096,"invalid outcome")
    denom,terms=recipe
    return Fraction(sum((-n if (outcome&mask).bit_count()%2 else n) for k,mask,n in terms if k==setting),denom)

@lru_cache(maxsize=None)
def entries(word):
    # Evaluate the four local matrices on |0> and |1>. Sparse output includes
    # both ordered halves of the matrix and separately indexes real/imaginary parts.
    factors=[(j,a) for j,a in enumerate(word) if a!="I"]
    result=[]
    for column,s in enumerate(STATES):
        t=s;phase=0
        for j,a in factors:
            bit=(s>>j)&1
            if a=="X":t^=1<<j
            elif a=="Y":
                t^=1<<j
                phase+=(3 if bit else 1)
            else:phase+=2*bit
        if t in INDEX:
            key=2*(225*INDEX[t]+column)+(phase&1)
            result.append((key,-1 if phase&2 else 1))
    return tuple(result)

def add(matrix,word,c):
    for key,phase in entries(word):matrix[key]+=c*phase
def check_row(target,recipe,bases):
    denominator,terms=recipe
    require(type(denominator) is int and denominator>0,"invalid denominator")
    diff=defaultdict(int);add(diff,target,-denominator)
    seen=set()
    for k,mask,weight in terms:
        require(type(k) is int and 0<=k<len(bases) and type(weight) is int and weight and (k,mask) not in seen,"bad parity coefficient")
        seen.add((k,mask));add(diff,word_from(bases[k],mask),weight)
    require(not any(diff.values()),f"projected operator mismatch for {target}")

def load_data(k):
    words=(HERE.parents[2]/"inputs"/"LiHJW.txt").read_text(encoding="ascii").splitlines()
    require(sha256(("\n".join(words)+"\n").encode()).hexdigest()=="3f8297cca8a8c23bdf0aa27645233f60ec2bdd5140e0681d5682292bf448546b","source support checksum")
    proof=unpack(f"operators-{k}.json.gz")
    bases=proof["settings"];rows=proof["recipes"]
    require(len(bases)==len(set(bases))==k and all(len(b)==12 and set(b)<=set("XYZ") for b in bases),"invalid settings")
    require(len(words)==len(set(words))==len(rows)==631,"invalid row count")
    return words,bases,rows

def check_energy(k,words,bases):
    coefs=unpack("coefficients.json.gz")
    require(len(coefs)==len(words),"source coefficient count")
    source="".join(w+"\n"+c+"\n" for w,c in zip(words,coefs))
    require(sha256(source.encode()).hexdigest()=="204345ef1549387b51675825541d565e740d210029f0ae105f84c5ce210138b7","archive coefficient checksum")
    energy=unpack(f"energy-{k}.json.gz")
    require(energy["settings"]==bases,"energy uses different bases")
    raw=[Fraction(c) for c in coefs];den=energy["coefficient_denominator"]
    require(type(den) is int and den>0,"energy denominator")
    common=lcm(den,*(q.denominator for q in raw))
    diff=defaultdict(int);vacuum=0
    for w,c in zip(words,raw):
        a=-int(common*c);add(diff,w,a)
        if not set(w)&set("XY"):vacuum+=a
    shot_terms=[]
    for i,w,n in energy["terms"]:
        require(type(i) is int and 0<=i<k and type(n) is int and n and len(w)==12 and
                all(a=="I" or a==b for a,b in zip(w,bases[i])),"invalid energy parity")
        a=n*(common//den);add(diff,w,a)
        if not set(w)&set("XY"):vacuum+=a
        shot_terms.append((i,sum(1<<j for j,c in enumerate(w) if c!="I"),n))
    require(not any(diff.values()),"numeric energy matrix mismatch")
    require(vacuum!=0,"leakage control unexpectedly reproduced the vacuum energy")
    return (den,shot_terms),Fraction(vacuum,common)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--settings",type=int,choices=[11,12],default=11)
    p.add_argument("--shot",nargs=3,metavar=("WORD_OR_ENERGY","SETTING","OUTCOME"),
                   help="zero-based setting and integer outcome (decimal, 0b binary or 0x hexadecimal)")
    a=p.parse_args();words,bases,rows=load_data(a.settings)
    for w,r in zip(words,rows):check_row(w,r,bases)
    # Plant a wrong sign in a parity with a nonzero action on this sector.
    index=next(i for i,w in enumerate(words) if w!="I"*12 and len(rows[i][1])>1)
    den,terms=rows[index];broken=[list(t) for t in terms]
    j=next(j for j,(k,m,n) in enumerate(broken) if entries(word_from(bases[k],m)))
    broken[j][2]*=-1
    try:check_row(words[index],(den,broken),bases)
    except ValueError as e:require("projected operator mismatch" in str(e),"wrong failure in sign control")
    else:raise ValueError("mutated recipe accepted")
    energy,leak=check_energy(a.settings,words,bases)
    print(f"Verified {len(rows)} complete 225 x 225 complex operator identities in {len(bases)} settings.")
    print(f"Verified the archived energy with {len(energy[1])} nonzero parity coefficients.")
    print(f"Wrong-sign control rejected. Outside-sector vacuum energy discrepancy: {float(leak):.9g} hartree.")
    if a.shot:
        w,k,y=a.shot;k=int(k);require(0<=k<len(bases),"invalid setting index")
        recipe=energy if w.lower()=="energy" else rows[words.index(w)]
        print(shot_value(recipe,k,int(y,0)))
if __name__=="__main__":main()
