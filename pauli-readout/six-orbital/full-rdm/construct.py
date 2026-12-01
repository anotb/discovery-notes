from span import *
from math import lcm
from fractions import Fraction
import gzip,sys

def build(settings):
    f=f12()
    one=Family(12,f.states,[[(i,) for i in range(6)],[(i,) for i in range(6,12)]])
    recipes=[]
    for family in (f,one):
        result=family.assess(settings,want_scores=True)
        assert not sum(result["missing"].values())
        for (I,J,phase),values in result["recipes"].items():
            coeffs=[Fraction(str(c))/2 for *_,c in values]
            den=lcm(*(a.denominator for a in coeffs))
            terms=[[k,x,t,int(a*den)] for (k,x,t,c),a in zip(values,coeffs)]
            recipes.append([I,J,phase,den,terms])
    return dict(sector=[2,2],settings=settings,recipes=recipes)
if __name__=="__main__":
    settings=json.loads(Path(sys.argv[1]).read_bytes());data=build(settings)
    out=Path(sys.argv[2]);out.write_bytes(gzip.compress(json.dumps(data,separators=(",",":")).encode(),mtime=0))
    print(len(settings),"settings",len(data["recipes"]),"recipes",sum(len(r[-1]) for r in data["recipes"]),"contributions",out.stat().st_size,"compressed bytes")
