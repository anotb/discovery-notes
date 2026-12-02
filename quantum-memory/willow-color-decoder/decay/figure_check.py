"""Read the two Nature vector figures and compare their plotted curves with the shot totals."""
import argparse
import json
from pathlib import Path
import numpy as np
import pymupdf


def paths(pdf):
    with pymupdf.open(pdf) as document:
        return document[2].get_drawings()


def vertices(path):
    items=path["items"]
    assert all(item[0]=="l" for item in items)
    return np.array([item[1] for item in items]+[items[-1][-1]])


def check_recent(pdf,heldout,training=None):
    d=paths(pdf)
    # Fig 3b, right panel. X tick marks are 0,25,50 cycles.
    # Y tick marks are .3,.4,...,1 on a logarithmic scale.
    sx,x0=np.polyfit([0,25,50],[d[k]['rect'].x0 for k in range(31,34)],1)
    sy,y0=np.polyfit(np.log(np.arange(3,11)/10),[d[k]['rect'].y0 for k in range(34,42)],1)
    for file,k in [(heldout,42),(training,55)]:
        if not file: continue
        obs=json.loads(Path(file).read_text())['runs']
        fp=1-2*np.mean(np.array([q["calibrated"]/q["shots"] for q in obs]).reshape(2,12),axis=0)
        steps=np.arange(6,51,4)
        marker_center=np.array([(d[j]['rect'].y1+d[j]['rect'].y0)/2 for j in range(k+1,k+13)])
        assert np.max(abs(fp-np.exp((marker_center-y0)/sy)))<4e-6
        slope,ic=np.polyfit(steps,np.log(fp),1,w=fp/np.sqrt(1-fp*fp))
        points=vertices(d[k])
        cycles=(points[:,0]-x0)/sx
        pred=y0+sy*(ic+cycles*slope)
        difference=float(np.max(abs(points[:,1]-pred)))
        assert difference < .0012
        print(file,"2026 fit max absolute distance from plotted line (typographic points)",difference)


def check_older(pdf,causal):
    d=paths(pdf)
    sx,x0=np.polyfit(np.arange(5,31,5),[d[k]['rect'].x0 for k in range(79,85)],1)
    sy,y0=np.polyfit([.1,.2,.3,.4],[d[k]['rect'].y0 for k in range(90,94)],1)
    markers=np.array([vertices(d[j])[:-1].mean(axis=0) for j in range(124,137)])
    rows=json.loads(Path(causal).read_text()); rounds=np.arange(5,30,2)
    probs=np.array([r['errors']/r['shots'] for r in rows]).reshape(2,13).mean(axis=0)
    assert np.max(abs(probs-(markers[:,1]-y0)/sy))<2e-6
    assert np.max(abs(rounds-(markers[:,0]-x0)/sx))<.002
    from scipy.optimize import curve_fit
    def probability(n,amplitude,e):
        return .5*(1-amplitude*(1-2*e)**n)
    beta,_=curve_fit(probability,rounds,probs,[1,.01])
    draw=vertices(d[137])
    cycles=(draw[:,0]-x0)/sx
    pred=y0+sy*probability(cycles,*beta)
    err=float(np.max(abs(draw[:,1]-pred)))
    assert err < .002
    print("2025 pooled curve, per-cycle error (%)",100*beta[1],"max distance in PDF points",err)
    # The authors report individual fits per basis for the headline.
    # Their single plotted curve uses the arithmetic mean of the basis observations.


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--recent-pdf",type=Path)
    parser.add_argument("--heldout",type=Path)
    parser.add_argument("--training",type=Path)
    parser.add_argument("--older-pdf",type=Path)
    args=parser.parse_args()
    if args.recent_pdf:
        if not args.heldout: parser.error("--heldout is required with --recent-pdf")
        check_recent(args.recent_pdf,args.heldout,args.training)
    if args.older_pdf:
        check_older(args.older_pdf,Path(__file__).with_name("causal-2025.json"))
    if not (args.recent_pdf or args.older_pdf): parser.error("supply at least one paper PDF")
