"""Evaluate the frozen Bayer shift at paired depth and lateral placement errors."""
from itertools import product
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.fft import fft2,ifft2,fftfreq

HERE=Path(__file__).resolve().parent
WAVES=(.433,.467,.533,.567,.633,.667)


def poynting(ehx):
    ex,ey,hx,hy=ehx
    return .5*(ex*hy.conj()-ey*hx.conj()).real


def quadrant(power,x,y,band):
    moved=np.roll(power,(x,y),axis=(0,1))
    n=power.shape[0]//2
    regions=(moved[:n,:n],moved[n:,:n],moved[:n,n:],moved[n:,n:])
    selected=((0,),(1,2),(3,))[band]
    return sum(regions[i].sum() for i in selected)


def compare(fields_folder):
    arms={"parent":(0,2.2694694995880127),"candidate":(5,2.34)}
    lateral=(-5,-3,-2,-1,0,1,2,3,5)
    shifts=list(product(lateral,lateral,(-.05,0,.05)))
    measured={arm:np.zeros((len(shifts),3)) for arm in arms}
    for iw,w in enumerate(WAVES):
        with np.load(fields_folder/f"fields-1000-2.0-0-0-{w}.npz") as z:
            EH=np.stack([z[name] for name in ("ex","ey","hx","hy")])
            length=EH.shape[1];assert length==200
            f=2*np.pi*fftfreq(length,d=.01)
            kz=np.sqrt((2*np.pi*z["n"]/w)**2-f[:,None]**2-f[None,:]**2+0j)
            norm=z["transmission"].sum(axis=1)/poynting(EH).sum(axis=(0,1))
            fourier=fft2(EH,axes=(1,2))
        for arm,(offset,reference_depth) in arms.items():
            for depth in (-.05,0,.05):
                phase=np.exp(1j*(reference_depth+depth-2.0)*kz)
                fields=ifft2(fourier*phase[None,:,:,None],axes=(1,2))
                power=(poynting(fields)*norm).mean(axis=-1)
                for i,(x,y,dz) in enumerate(shifts):
                    if dz==depth:
                        measured[arm][i,iw//2]+=quadrant(power,x+offset,y+offset,iw//2)/2
    min_score={arm:m.min(axis=1) for arm,m in measured.items()}
    nominal=shifts.index((0,0,0))
    for arm,ref in (("parent",.5104963368285815),("candidate",.5244362289059454)):
        assert abs(min_score[arm][nominal]-ref)<.00015,(arm,min_score[arm][nominal],ref)
    out={"nominal":{arm:float(v[nominal]) for arm,v in min_score.items()},"scenarios":[]}
    for name,vals in (("20nm",[-2,-1,0,1,2]),("50nm",[-5,-3,0,3,5])):
        ii=[i for i,(x,y,z) in enumerate(shifts) if x in vals and y in vals]
        assert len(ii)==75
        row={arm:{"worst":float(v[ii].min()),"mean":float(v[ii].mean()),
                  "worst_offset_nm":[round(k*scale) for k,scale in zip(shifts[ii[int(np.argmin(v[ii]))]],(10,10,1000))]}
             for arm,v in min_score.items()}
        d=min_score["candidate"][ii]-min_score["parent"][ii]
        row.update(scenario=name,paired_wins=int((d>0).sum()),smallest_advantage=float(d.min()),largest_advantage=float(d.max()))
        out["scenarios"].append(row)
    return out


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("fields_folder",type=Path)
    ap.add_argument("--output",type=Path)
    args=ap.parse_args()
    o=compare(args.fields_folder)
    print(json.dumps(o,indent=2))
    if args.output:
        args.output.write_text(json.dumps(o,indent=2)+"\n")
