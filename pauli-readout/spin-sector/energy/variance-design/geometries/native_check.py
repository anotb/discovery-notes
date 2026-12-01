"""Ground-state Born variance from native occupation matrices and product-basis bras."""
import argparse,hashlib,itertools,json,os
from pathlib import Path
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
R=Path(__file__).resolve().parent
def action(word):
 return sum(1<<i for i,c in enumerate(word) if c in 'XY'),sum(1<<i for i,c in enumerate(word) if c in 'YZ')
def native_ground(data):
 st=np.asarray([s for s in range(4096) if (s&0x555).bit_count()==2 and (s&0xaaa).bit_count()==2]); lookup={int(v):i for i,v in enumerate(st)}
 h=np.zeros((225,225))
 for w,v in data['native_coefficients'].items():
  x,z=action(w);val=float.fromhex(v);assert (x&z).bit_count()%2==0
  for i,s in enumerate(st):
   j=lookup.get(int(s)^x)
   if j is not None:h[j,i]+=(-1)**((x&z).bit_count()//2+(int(s)&z).bit_count())*val
 assert np.array_equal(h,h.T)
 E,V=np.linalg.eigh(h); psi=V[:,0];return st,psi,E[0],np.linalg.norm(h@psi-E[0]*psi)
def block_wave(states,psi):
 pi=[0,2,4,6,8,10,1,3,5,7,9,11]
 pairs=[(i,j) for i,j in itertools.combinations(range(12),2) if pi[i]>pi[j]]
 out=[];coeff=[]
 for s,c in zip(states,psi):
  b=sum(((int(s)>>v)&1)<<j for j,v in enumerate(pi))
  out.append(b);coeff.append((-1)**sum((b>>i)&(b>>j)&1 for i,j in pairs)*c)
 return np.array(out,dtype=np.int32),np.array(coeff)
def probs(basis,st,wave,ids,par,pop):
 trans,y=action(''.join('Y' if c=='Y' else 'X' if c=='X' else 'I' for c in basis)); zm=4095^trans
 phase=np.asarray([(-1j)**int(v) for v in pop[st&y]])
 output=np.zeros(4096)
 for p in np.unique(st&zm):
  i=np.flatnonzero((st&zm)==p);o=ids[(ids&zm)==p]
  signs=par[np.bitwise_and.outer(o&trans,st[i])]
  amps=signs@(phase[i]*wave[i]);output[o]=(np.abs(amps)**2)/2**trans.bit_count()
 assert abs(output.sum()-1)<3e-13;return output
def check(root):
 lock=json.loads((root/'freeze.json').read_bytes());r=json.loads((root/'results.json').read_bytes());assert hashlib.sha256((root/'freeze.json').read_bytes()).hexdigest()==r['freeze_sha256']
 ids=np.arange(4096,dtype=np.int32);pop=np.array([i.bit_count()for i in range(4096)],dtype=np.int8);par=1-2*(pop%2)
 out={};tolerance=1e-10
 for b,g in lock['geometries'].items():
  data=json.loads((root/'inputs'/(b+'.json')).read_bytes());idx,psi,energy,residual=native_ground(data);st,wave=block_wave(idx,psi)
  e=abs(float(energy)-r['geometries'][b]['ground']['energy_by_spin_up']['2']);assert e<tolerance
  table={};wmax=0
  for name,row in g['panels'].items():
   p=root/'frozen'/row['file'];assert hashlib.sha256(p.read_bytes()).hexdigest()==row['sha256']
   with np.load(p,allow_pickle=False) as a:
    vari=[];means=[]
    for axis,score in zip(a['bases'],a['scores']):
     if axis not in table:table[axis]=probs(axis,st,wave,ids,par,pop)
     q=table[axis];mean=q@score;means.append(mean);vari.append(q@((score-mean)**2))
    assert abs(float(a['constant'])+sum(means)-energy)<tolerance
    for k in ('uniform','bounded','trained'):
     value=float(np.sum(np.asarray(vari)/a[k]));v0=r['geometries'][b]['panels'][name]['policies'][k]['variance_ha2']
     rel=abs(value/v0-1);assert rel<tolerance
     wmax=max(wmax,rel)
  out[b]=dict(native_energy=float(energy),native_eigenpair_residual=float(residual),max_energy_difference=e,max_relative_variance_difference=wmax)
 print(len(out),'geometries; max relative variance discrepancy',max(t['max_relative_variance_difference'] for t in out.values()),flush=True)
 return out
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('directory',nargs='?',type=Path,default=R);check(p.parse_args().directory)
