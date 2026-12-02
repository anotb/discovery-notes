"""Draw the observed coincidence excess with stratified shot-pair standard errors."""
from pathlib import Path
import json,math
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from replay import HERE,aggregate,primary

def rate(rows,k):
    runs=[r for r in rows if str(k) in r['lags']]
    stats=[(r['lags'][str(k)],r['shots']//2) for r in runs]
    n=sum(s['n'] for s,_ in stats)
    v=sum(m/(m-1)*(s['q']-s['s']**2/m) for s,m in stats)
    return 1e4*aggregate(rows,k)['covariance'],1.96e4*math.sqrt(v)/n

def midpoint(rows):
    counts=[r['midpoint_hist'] for r in rows if 'midpoint_hist' in r]
    v=0
    for h in counts:
        m=sum(h.values());s=sum(int(k)*q for k,q in h.items());s2=sum(int(k)**2*q for k,q in h.items())
        v+=m/(m-1)*(s2-s*s/m)
    cov,_,shots=primary(rows)
    return 1e4*cov,1.96e4*math.sqrt(v)/(36*shots)

rows=json.loads((HERE/'counts.json').read_bytes())['runs']
old=[r for r in rows if r['study']=='superdense'];new=[r for r in rows if r['study']=='fine_tuning']
a=[r for r in new if r['condition']=='traditional_calibration'];b=[r for r in new if r['condition']!='traditional_calibration']
groups=[('2024 colour code',old,'#263a74'),('Willow, traditional',a,'#26776d'),('Willow, fine-tuned',b,'#aa5120')]
fig,axes=plt.subplots(1,2,figsize=(10,4.7),width_ratios=[1.15,1],layout='constrained')
for ax in axes:
    ax.spines[['top','right','left']].set_visible(False)
    ax.grid(axis='y',color='#e7e9ec',lw=.8);ax.set_axisbelow(True);ax.axhline(0,lw=.9,color='#777d86')
ax=axes[0]
for j,(name,sample,c) in enumerate(groups):
    xs=[];ys=[];es=[]
    for k in [2,3,6,12,24]:
        if not any(str(k) in r['lags'] for r in sample):continue
        y,e=rate(sample,k);xs.append(math.log2(k)+(j-1)*.055);ys.append(y);es.append(e)
    ax.errorbar(xs,ys,yerr=es,color=c,fmt='o-',ms=4.6,lw=1.6,capsize=2.3,label=name)
ax.set_xticks([math.log2(k) for k in [2,3,6,12,24]],['2','3','6','12','24']);ax.set_xlabel('Separation in correction rounds')
ax.set_ylabel('Excess coincidences per 10,000 check pairs')
ax.set_title('Across eligible interior rounds',loc='left',fontweight='bold',fontsize=11);ax.legend(frameon=False,fontsize=8,loc='upper right')
ax=axes[1]
for i,sample in enumerate([a,b]):
    for off,(label,fun,fmt) in enumerate([('Middle of circuit',midpoint,'o'),('Eligible offsets',lambda v:rate(v,6),'s')]):
        y,e=fun(sample);ax.errorbar(i+(off-.5)*.14,y,yerr=e,fmt=fmt,ms=5.5,lw=1.5,capsize=4,color=['#66727b','#202c42'][off])
ax.set_xlim(-.55,1.55);ax.set_xticks([0,1],['Traditional','Fine-tuned']);ax.set_xlabel('Willow calibration')
ax.set_title('Six-round estimate on Willow',loc='left',fontweight='bold',fontsize=11)
ax.legend(handles=[Line2D([0],[0],marker='o',color='#66727b',linestyle='none',label='Middle of circuit'),Line2D([0],[0],marker='s',color='#202c42',linestyle='none',label='Eligible offsets')],loc='lower right',frameon=False,fontsize=8)
fig.suptitle('How often does the same check fire again?',x=.03,ha='left',fontweight='bold',fontsize=16)
fig.savefig(HERE/'same-check-coincidences.png',dpi=175)
