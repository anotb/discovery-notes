"""Plot the measured resonance and split the local charge increase by final connectivity."""
import gzip
import json
import math
from pathlib import Path
import statistics
import matplotlib.pyplot as plt
import numpy as np
from verify import analyze, EVENTS

HERE=Path(__file__).resolve().parent
with gzip.open(HERE/'counts.json.gz','rt',encoding='utf8') as fp:
    groups=json.load(fp)
rows={(r['arm'],r['coupling'],r['he']):r for r in groups}
fields=[1,1.4,1.8,2.2,2.6,3]
fig,(left,right)=plt.subplots(1,2,figsize=(10.2,3.9),gridspec_kw={'width_ratios':[1.55,1.]},layout='constrained')
fig.set_facecolor('#faf9f6')
for ax in (left,right):
    ax.set_facecolor('#faf9f6')
    ax.spines[['top','right','left']].set_visible(False)
    ax.spines['bottom'].set_color('#a7aba5')
    ax.tick_params(axis='both',length=0,pad=5,colors='#333a39',labelsize=10)
    ax.grid(axis='y',color='#dde0da',lw=.8)
    ax.set_axisbelow(True)
left.axvspan(1.8,2.2,color='#e8ede6',zorder=0)
def block_summary(field,coupling,measure):
    r=rows['wala+string',coupling,field]
    rates=[sum(v for i,v in enumerate(b[1]) if EVENTS[measure](i))/sum(b[1]) for b in r['blocks']]
    return statistics.mean(rates),statistics.stdev(rates)/math.sqrt(30)
for event,sign,color,label in [('connected',-1,'#005b64','Loss of all connecting paths'),('A1',1,'#ac4f25','Charge gain at A1')]:
    ys=[];se=[]
    for h in fields:
        x,e=block_summary(h,.5,event);y,f=block_summary(h,0.,event)
        ys.append(100*sign*(x-y));se.append(100*math.sqrt(e**2+f**2))
    left.errorbar(fields,ys,yerr=1.96*np.array(se),fmt='o-',lw=2.3,markersize=5,capsize=2.8,color=color,label=label)
left.set(xticks=fields,xlabel='Electric field $h_E/J_E$',ylabel='Change from zero coupling (percentage points)',ylim=(0,36),title='Increasing the pair-creation coupling')
left.legend(frameon=False,loc='lower center',fontsize=9)
values=analyze()['contrasts']
results=[next(r for r in values if r['arm']=='string' and r['selection']=='selected' and r['coupling']==.5 and r['event']==e) for e in ['A1_without_route','A1_with_route']]
y=[100*d['estimate'] for d in results]
err=np.array([[100*(d['estimate']-d['welch_95'][0]) for d in results],[100*(d['welch_95'][1]-d['estimate']) for d in results]])
right.bar([0,1],y,color=['#005b64','#758482'],width=.55)
right.errorbar([0,1],y,yerr=err,fmt='none',ecolor='#243b3c',lw=1.5,capsize=4)
right.axhline(0,color='#87948f',lw=1)
right.set(xticks=[0,1],xticklabels=['No route','Route present'],ylabel='Central-field contrast (percentage points)',ylim=(-2,15),title='Where the extra charge appeared')
for i,v in enumerate(y):right.text(i,results[i]['welch_95'][1]*100+.45,f'{v:+.2f}',ha='center',fontsize=11,weight='bold')
fig.savefig(HERE/'path-resonance.png',dpi=150)
