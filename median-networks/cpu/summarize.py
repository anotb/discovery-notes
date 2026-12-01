"""Compute medians and paired round-by-round changes from the complete timing logs."""
import argparse
from io import StringIO
from zipfile import ZipFile
import csv
from collections import defaultdict
import json
from pathlib import Path
from statistics import median, quantiles

HERE=Path(__file__).resolve().parent


def read(stream, ref):
    cells=defaultdict(lambda:defaultdict(dict))
    for row in csv.DictReader(stream):
        key=int(row['N']),row['mode'],row['data']
        val=cells[key][row['network']]
        r=int(row['round'])
        assert r not in val
        val[r]=float(row['ns_per_window'])
    out=[]
    for (n,mode,data),networks in sorted(cells.items()):
        times={k:median(r.values()) for k,r in networks.items()}
        expected=40 if n==25 else 36
        assert all(set(z)==set(range(expected)) for z in networks.values())
        new=networks['newnet']
        fastest=min((k for k in times if k!='newnet'),key=times.get)
        refs=dict(ref[n],fastest_measured=fastest)
        comps={}
        for what,k in refs.items():
            diffs=[100*(1-new[r]/networks[k][r]) for r in range(expected)]
            q25,_,q75=quantiles(diffs,n=4,method='inclusive')
            comps[what]=dict(key=k,paired_percent_less_time=median(diffs),q25=q25,q75=q75)
        record=dict(N=n,mode=mode,data=data,new_ns=times['newnet'],medians=times,comparisons=comps)
        out.append(record)
        print(n,mode,data,f"{times['newnet']:.3f}",' '.join(f"{k}: {v['paired_percent_less_time']:+.2f}% [{v['q25']:+.1f},{v['q75']:+.1f}]" for k,v in comps.items()))
    return out


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-dir',type=Path,help='Directory containing fresh windows.csv and image.csv.')
    args=parser.parse_args()
    files=json.loads((HERE/'sources.json').read_text())['networks']
    refs=defaultdict(dict)
    for n in {f['N'] for f in files}:
        options=[f for f in files if f['N']==n and f['entry'].startswith('archive/')]
        for name,keys in [('count',('L','D')),('depth',('D','L'))]:
            t=min(options,key=lambda z:(z[keys[0]],z[keys[1]]))
            refs[n][name]=f"a{t['L']}_{t['D']}"
    if args.data_dir:
        for name in ['image.csv','windows.csv']:
            print(name)
            with (args.data_dir/name).open() as f:read(f,refs)
    else:
        with ZipFile(HERE/'timings.zip') as z:
            for name in ['image.csv','windows.csv','image-repeat.csv','windows-repeat.csv']:
                print(name)
                read(StringIO(z.read(name).decode()),refs)

if __name__=='__main__':main()
