"""Chart a reference-selected component for each of the two primary candidates."""
import json
import matplotlib.pyplot as plt
import numpy as np
from accelerometers import HERE,TEMPLATES,STATIONS,sec,trace

if __name__=="__main__":
    result=json.loads((HERE/"accelerometers.json").read_text())
    fig,axes=plt.subplots(2,2,figsize=(10.6,5.9),sharey=True)
    for row,key in enumerate(('a','c')):
        a,b,reference,_=TEMPLATES[key]
        for col,st in enumerate(('NP.5499.--','CI.MIS.00')):
            ref,cand=trace(st,sec(a)),trace(st,sec(b))
            r=next(s for s in result[key]["stations"] if s["station"]==st)
            d=np.hypot(STATIONS[st],12.)
            start=d/6.-.8;stop=d/3.3+2.5
            i,j=round((95+start)*50),round((95+stop)*50)
            ch=max(sorted(ref.keys()&cand.keys()),key=lambda s: np.linalg.norm(ref[s][i:j]))
            lag=round(r["best_lag_s"]*50)
            xx=ref[ch][i:j].copy(); yy=cand[ch][i+lag:j+lag].copy()
            xx-=xx.mean(); yy-=yy.mean()
            xx/=np.sqrt(np.mean(xx**2));yy/=np.sqrt(np.mean(yy**2))
            ax=axes[row,col]
            t=np.arange(len(xx))*.02+start
            ax.plot(t,yy,color='#303238',lw=.95,alpha=.85,label='Candidate')
            ax.plot(t,xx,color='#b04421',lw=.8,alpha=.85,label='Cataloged reference')
            ax.set_title(f'{b[11:]} UTC · {st.split(".")[0]}.{st.split(".")[1]} HN{ch}',loc='left',fontsize=11)
            ax.text(.01,.03,f'3-component r = {r["best_cc"]:.2f} at {r["best_lag_s"]:+.2f} s',transform=ax.transAxes,fontsize=8,
                    bbox={'facecolor':'white','alpha':.9,'edgecolor':'none'})
            ax.grid(alpha=.15);ax.spines[['top','right']].set_visible(False)
            ax.set_xlim(t.min(),t.max());ax.set_ylim(-9.,9.)
            if row==1:ax.set_xlabel('Seconds after candidate origin')
            if col==0:ax.set_ylabel('Normalized amplitude')
            ax.tick_params(labelsize=8)
    axes[0,1].legend(loc='upper right',frameon=False,fontsize=8)
    fig.suptitle('Two candidate aftershocks on previously withheld accelerometers',x=.083,y=.975,ha='left',fontsize=17)
    fig.text(.084,.899,'Manhattan Beach sequence · 28 November 2026 · Southern California Earthquake Data Center',fontsize=10,color='#444444')
    fig.text(.084,.045,'The channel was chosen by amplitude in the reference event. Each curve is scaled to its own RMS. '
             'The correlation uses all three axes.',fontsize=8)
    fig.text(.084,.020,'References: CI41581736 (upper panels) and CI41581936 (lower). Time shifts were limited to ±0.10 s. '
             'Filter: 4–15 Hz.',fontsize=8)
    fig.subplots_adjust(left=.085,right=.977,bottom=.15,top=.817,hspace=.41,wspace=.14)
    fig.savefig(HERE/'acceleration-check.png',dpi=150)
