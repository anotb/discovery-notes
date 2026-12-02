from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'ideal'))
import numpy as np,simulate as s
out=[];s.DT=.2
route=s.reachability();stars={v:1-2*(np.bitwise_count(s.WORDS & mask).astype('int8')%2) for v,mask in s.STARS.items()}
for h in [1.,1.4,1.8,2.2,2.6,3.]:
 s.HE=h;theta=s.mean_field_theta(5,4)
 for lam in [0.,.25,.5]:
  for string in [True,False]:
   phase=np.exp(1j*s.DT*sum((-z if string and v in s.ENDPOINTS else z) for v,z in stars.items()))
   rx=np.array([[np.cos(lam*s.DT),1j*np.sin(lam*s.DT)],[1j*np.sin(lam*s.DT),np.cos(lam*s.DT)]])
   field=rx@s.plus_xz(0,h);state=s.wala(theta,string)
   for i in range(10):state=s.evolve(state,phase,field,'recirq')
   p=abs(state)**2;assert abs(p.sum()-1)<2e-12
   if lam==0 and string:assert abs(p[route].sum()-1)<2e-12
   out.append(dict(he=h,lam=lam,string=string,A1=float(p[stars[14]==-1].sum()),connected=float(p[route].sum())))
Path(__file__).with_name('ideal.json').write_text(json.dumps(out,indent=2)+'\n')
