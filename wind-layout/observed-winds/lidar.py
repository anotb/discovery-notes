"""Evaluate preconstruction Borssele floating lidar by pairing the same height/time."""
from datetime import datetime, timedelta
from pathlib import Path
import csv
import json
import numpy as np
from replay import HERE, load, farm_power, remaining_speed


def extract(site,height):
    samples={}
    duplicates=0
    conflicts=set()
    for p in sorted((HERE/'rvo').glob(f'{site}_*.csv')):
        lines=p.read_text(encoding='latin1').splitlines()
        header=next(i for i,l in enumerate(lines) if l.upper().startswith('TIMESTAMP'))
        names=[k.strip() for k in lines[header].split(';')]
        i=names.index(f'WindDir{height:03d}m deg')
        j=names.index(f'WindSpeed{height:03d}mh m/s')
        for row in csv.reader(lines[header+1:],delimiter=';'):
            if not row or not row[0].strip():continue
            now=row[0].strip()
            d,v=float(row[i]),float(row[j])
            valid=0<=d<=360 and 0<=v<100
            val=(d,v) if valid else None
            if now in samples:
                duplicates+=1
                if samples[now] is not None and val is not None and samples[now]!=val:
                    conflicts.add(now)
            if val is not None or now not in samples:
                samples[now]=val
    for now in conflicts:
        samples[now]=None
    dates=sorted(samples)
    good=[t for t in dates if samples[t] is not None]
    x=np.array([samples[t] for t in good])
    return good,x[:,0],x[:,1],dates,duplicates,len(conflicts)


def score(layouts,d,v):
    power=np.empty((3,len(v)))
    sort=np.argsort(d)
    unique,positions=np.unique(d[sort],return_index=True)
    for dr,ix in zip(unique,np.split(sort,positions[1:])):
        for i,xy in enumerate(layouts):
            power[i,ix]=farm_power(v[ix],remaining_speed(xy,dr))
    return power


def main():
    layouts=load()
    results=[]
    for record in json.loads((HERE/'rvo_manifest.json').read_text()):
        import hashlib
        for f in record['output']:
            p=HERE/'rvo'/f['filename']
            assert hashlib.sha256(p.read_bytes()).hexdigest()==f['sha256'],p
    paired={}
    for site in (1,2):
        for height in (120,100,140):
            times,d,v,dates,duplicates,conflict=extract(site,height)
            powers=score(layouts,d,v)
            if height==120: paired[site]=(times,powers)
            labels=np.array([t[:7] for t in times])
            for part in ['all']+sorted({t[:4] for t in dates})+sorted({t[:7] for t in dates}):
                valid=np.ones(len(times),dtype=bool) if part=='all' else np.char.startswith(labels,part)
                period_dates=[t for t in dates if part=='all' or t.startswith(part)]
                a,b=[datetime.fromisoformat(t) for t in (period_dates[0],period_dates[-1])]
                mean=powers[:,valid].mean(axis=1)*8760 if valid.any() else np.full(3,np.nan)
                actual=powers[:,valid].sum(axis=1)/6
                result=dict(site=site,height_m=height,period=part,first=a.isoformat(),last=b.isoformat(),
                    span_slots=1+round((b-a).total_seconds()/600),reported_slots=len(period_dates),
                    usable=int(valid.sum()),invalid=len(period_dates)-int(valid.sum()),zero_speed=int(np.sum(valid&(v==0))),
                    duplicate_rows_global=duplicates,conflicting_timestamps_global=conflict,
                    angles=int(np.unique(d[valid]).size),DEBO_MWh8760=float(mean[0]),nominal_gain_MWh8760=float(mean[1]-mean[0]),
                    all_bearing_gain_MWh8760=float(mean[2]-mean[0]),nominal_sample_MWh=float(actual[1]-actual[0]),
                    all_bearing_sample_MWh=float(actual[2]-actual[0]))
                results.append(result)
                if part=='all':
                    print('site',site,'height',height,'duplicates',duplicates,'conflicts',conflict,result,flush=True)
    with (HERE/'lidar_results.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=results[0]);w.writeheader();w.writerows(results)
    shared,i,j=np.intersect1d(paired[1][0],paired[2][0],return_indices=True)
    comparison={}
    for site,indices in [(1,i),(2,j)]:
        means=paired[site][1][:,indices].mean(axis=1)*8760
        comparison[site]=dict(records=len(indices),first=str(shared[0]),last=str(shared[-1]),
                              nominal_MWh8760=float(means[1]-means[0]),all_bearing_MWh8760=float(means[2]-means[0]))
    (HERE/'matched_120m.json').write_text(json.dumps(comparison,indent=2)+'\n')
    print('Time-matched sites',comparison)


if __name__=='__main__':
    main()
