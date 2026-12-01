# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0","PyYAML==6.0.3"]
# ///
"""Independent 120-bit real-ball check of all integer-degree conditional gains."""
import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
from time import perf_counter
from flint import arb, fmpq, ctx
import yaml
ctx.prec=120
ctx.threads=1
here=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument("--candidate",type=Path,default=here/"coordinates-2b7db095.json")
parser.add_argument("--archive",type=Path,required=True)
parser.add_argument("--out",type=Path,required=True)
parser.add_argument("--extra-angle",nargs="*",default=["157.96","157.97","352.5"])
args=parser.parse_args()
expected_hash="2b7db095169e3bfce44381c1af987c5ba8575deadb83f5999773a7a951472255"
def sha(p):return hashlib.sha256(p.read_bytes().replace(b"\r\n",b"\n")).hexdigest()
def load_yaml(p):return yaml.load(p.read_text(),Loader=yaml.BaseLoader)
def rational(x):
    v=Fraction(str(x));return fmpq(v.numerator,v.denominator)
def ball(x):return arb(rational(x))
def pairs(xy):
    xy=[(rational(x),rational(y)) for x,y in xy]
    return [(i,j,arb(x-a),arb(y-b)) for i,(x,y) in enumerate(xy) for j,(a,b) in enumerate(xy[:i])]


def squared_boundary_margin(point,ring):
    x,y=point
    winding=0
    nearest=None
    for (ax,ay),(bx,by) in zip(ring,ring[1:]+ring[:1]):
        dx,dy=bx-ax,by-ay
        cross=dx*(y-ay)-dy*(x-ax)
        if ay<=y<by and cross>0:winding+=1
        if by<=y<ay and cross<0:winding-=1
        t=max(0,min(1,((x-ax)*dx+(y-ay)*dy)/(dx*dx+dy*dy)))
        squared=(x-ax-t*dx)**2+(y-ay-t*dy)**2
        nearest=squared if nearest is None else min(nearest,squared)
    return nearest if winding else -nearest

def geometry(xy,shapes):
    def sdist(v):
        return math.copysign(math.sqrt(float(abs(v))),float(v))
    points=[tuple(Fraction(str(v)) for v in p) for p in xy]
    rings={k:[tuple(Fraction(v) for v in p) for p in path] for k,path in shapes.items()}
    allocation=dict.fromkeys(rings,0);bound=[]
    for point in points:
        sides={k:squared_boundary_margin(point,path) for k,path in rings.items()}
        owner=max(sides,key=sides.get)
        bound.append(sides[owner])
        allocation[owner]+=1
    pairs=[(sum((x-y)**2 for x,y in zip(p,q)),i+1,j+1) for i,p in enumerate(points) for j,q in enumerate(points[:i])]
    smallest,i,j=min(pairs)
    assert len(points)==81 and all(x>0 for x in bound) and smallest>396**2
    return {"allocation":allocation,"positive_hub_margins":len(bound),
            "positive_spacing_margins":len(pairs),"min_boundary_margin_m":sdist(min(bound)),
            "closest_boundary_turbine_1based":bound.index(min(bound))+1,
            "min_spacing_m":sdist(smallest),"min_spacing_margin_m":sdist(smallest)-396,
            "nearest_turbine_pair_1based":[j,i]}
coord=args.candidate
rose=args.archive/"src/input-files/wind/iea37-windrose-cs4.yaml"
debo=args.archive/"results/optimization-results/debo.yaml"
assert sha(coord)==expected_hash
assert sha(rose)=="5dd4a697dcf6ad49699c9054e06614b73292e48a89d33678501a3dad305879bb"
assert sha(debo)=="fab704ba71aedebc79f91e5341cada67ef3fd4bff7a0ebea04c8ed47846d3c99"
boundary=args.archive/"src/input-files/farms/iea37-boundary-cs4.yaml"
turbine=args.archive/"src/input-files/turbines/iea37-10mw.yaml"
assert sha(boundary)=="3e7cbe4701395feadb0d03538403168606ffb0077ae905c195c79e5ba7d2b038"
assert sha(turbine)=="3ff132ad619f5b978718ec203b88f5850b86bb17d879f381e757a54d391568b9"
ref=pairs(load_yaml(debo)["definitions"]["position"]["items"])
layout=json.loads(coord.read_bytes(),parse_float=str)
geometric=geometry(layout, load_yaml(boundary)["boundaries"])
test=pairs(layout)
assert len(ref)==len(test)==3240
wr=load_yaml(rose)["definitions"]["wind_inflow"]["properties"]
speed=list(map(ball,wr["speed"]["bins"]))
conditional=[[ball(x) for x in pi] for pi in wr["speed"]["frequency"]]
decay=ball(".0324555")
sigma_0=arb(198)/arb(8).sqrt()
numer=arb(198)**2/9
zero=arb(0);one=arb(1)
def energy(edges,s,c,law):
    loss=[zero]*81
    for i,j,x,y in edges:
        u=c*x+s*y
        if u.is_zero():continue
        v=-s*x+c*y
        sigma=sigma_0+decay*abs(u)
        deficit=(one-(one-numer/(sigma*sigma)).sqrt())**2 * (-(v/sigma)**2).exp()
        if u>0:loss[i]+=deficit
        elif u<0:loss[j]+=deficit
        else:
            envelope=zero.union(deficit).nonnegative_part()
            loss[i]+=envelope
            loss[j]+=envelope
    power=zero
    for q,prob in zip(speed,law):
        subtotal=zero
        for l in loss:
            v=q*(one-l.nonnegative_part().sqrt())
            # Every freestream speed is below 25 m/s, and the wake has no speedup.
            assert v<25
            fraction=((v-4)/7).max(zero).min(one)
            subtotal+=fraction**3
        power+=subtotal*prob
    return power*87600 # 10 MW per turbine, 8760 h/y.

def enclosure(x):
    # Use unambiguous integer endpoints sharing a power of 10.
    m,r,e=x.mid_rad_10exp(17)
    return [int(m-r),int(m+r),int(e)]

start=perf_counter()
gains=[]
for angle,law in enumerate(conditional):
    sine,cosine=arb.sin_cos_pi_fmpq(fmpq(270-angle,180))
    delta=(energy(test,sine,cosine,law)-energy(ref,sine,cosine,law))/sum(law)
    assert delta>0, (angle,delta)
    gains.append(delta)
k=min(range(360),key=lambda j:float(gains[j].mid()))
assert all(j==k or gains[k]<q for j,q in enumerate(gains))
widest=max(float(q.rad().abs_upper()) for q in gains)
o={"candidate_sha256":expected_hash,"arithmetic_bits":ctx.prec,"n_certified_positive":len(gains),"geometry":geometric,
   "weakest_degree":k,"weakest_annual_conditional_mwh":enclosure(gains[k]),
   "largest_ball_radius_mwh":widest,"gain_mwh_enclosures":[enclosure(q) for q in gains]}
o["off_grid_linear_conditionals"]=[]
for val in args.extra_angle:
    angle=Fraction(val);lo=angle.numerator//angle.denominator
    assert 0<=lo<360
    frac=ball(angle-lo)
    law=[(one-frac)*a+frac*b for a,b in zip(conditional[lo],conditional[(lo+1)%360])]
    trig_arg=(270-angle)/180
    s,c=arb.sin_cos_pi_fmpq(fmpq(trig_arg.numerator,trig_arg.denominator))
    delta=(energy(test,s,c,law)-energy(ref,s,c,law))/sum(law)
    o["off_grid_linear_conditionals"].append({"degree":str(val),"gain_mwh":enclosure(delta)})
    print(val,delta.str(20),flush=True)
args.out.write_text(json.dumps(o,indent=2)+"\n")
print("360 strict positives; weakest",k,gains[k].str(20),"max ball radius",widest,"seconds",perf_counter()-start,flush=True)
