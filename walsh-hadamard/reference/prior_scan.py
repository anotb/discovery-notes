"""Replay candidate eight-input straight-line witnesses from a pinned upstream ZIP."""
from fractions import Fraction
from pathlib import Path
from zipfile import ZipFile
from collections import Counter
import re,json,hashlib

DIR=Path(__file__).resolve().parent
H=[tuple((-1)**((i&j).bit_count()%2) for i in range(8)) for j in range(8)]
EMPTY=frozenset()

def replay(text):
    env={n+str(i):(tuple(int(j==i) for j in range(8)),0,EMPTY)
         for n in ('x','n') for i in range(8)}
    hits={}
    for op,line in enumerate(text.splitlines()):
        text=line.split('#')[0].strip()
        m=re.match(r'^(\w+)\s*=\s*([^=]+?)(?:\s*=.*)?$',text)
        if not m:continue
        name,e=m.groups()
        expr=e.replace(' ','').replace('(','').replace(')','').replace('+-','-')
        pat=r'([+-]?)(?:(\d+(?:/\d+)?)\*)?([A-Za-z]+\d*)'
        matches=list(re.finditer(pat,expr))
        if not 1<=len(matches)<=2 or ''.join(z.group(0) for z in matches)!=expr or any(z[3] not in env for z in matches):
            env.pop(name,None);continue
        terms=[(Fraction(z[2] or 1)*(-1 if z[1]=='-' else 1),env[z[3]]) for z in matches]
        if any(x==0 or (abs(x.numerator)&(abs(x.numerator)-1)) or (x.denominator&(x.denominator-1)) for x,_ in terms):
            env.pop(name,None);continue
        v=tuple(sum(a*t[0][i] for a,t in terms) for i in range(8))
        d=max(t[1] for a,t in terms)+(len(terms)==2)
        ancestors=frozenset.union(*(t[2] for a,t in terms))|({op} if len(terms)==2 else EMPTY)
        env[name]=v,d,ancestors
        if v[0] and v[0].numerator and not ((abs(v[0].numerator)&(abs(v[0].numerator)-1)) or (v[0].denominator&(v[0].denominator-1))):
            for j,h in enumerate(H):
                if all(y==v[0]*x for x,y in zip(h,v)) and (j not in hits or d<hits[j][0]):
                    hits[j]=d,ancestors
    if len(hits)==8:return len(frozenset.union(*(t[1] for t in hits.values()))), max(t[0] for t in hits.values())

if __name__=='__main__':
    z=ZipFile(DIR/'upstream.zip');report=[];seen=set()
    for fn in z.namelist():
        if not fn.endswith('.txt') or z.getinfo(fn).file_size>30000:continue
        name=fn.rsplit('/',1)[-1]
        if not re.search(r'(^|[^0-9])(?:h8|8gates|8|eight)(?:[^0-9]|$)',name,re.I):continue
        buf=z.read(fn);h=hashlib.sha256(buf).digest()
        if h in seen:continue
        seen.add(h);res=replay(buf.decode('utf8','ignore'))
        if res:report.append({'file':fn.split('/',1)[1],'gates':res[0],'depth':res[1]})
    print('unique candidate files',len(seen),'replayed',len(report),Counter((v['gates'],v['depth']) for v in report if v['gates']<=24))
    (DIR/'prior-scan.json').write_text(json.dumps(report,indent=2))
