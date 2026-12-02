"""Check full d3 causal AlphaQubit curves and rates against Nature Fig. 2c,d vector data."""
import argparse
import json
from pathlib import Path
from itertools import permutations
import numpy as np
import pymupdf
from fit import N, ROUNDS, rate


def main(paper,results):
    rows={r['run']:r for r in json.loads(results.read_text())['rows']}
    bad=np.array([rows[f'dataset_3/{patch}/{basis}/r{r:02d}']['neural_network_decoder'][0]
                  for patch in ['d3_east','d3_north','d3_west'] for basis in 'XZ' for r in ROUNDS])
    by_patch=bad.reshape(3,2,len(ROUNDS)).mean(1)
    with pymupdf.open(paper) as pub:
        paths=pub[2].get_drawings()
    def ym(i):
        box=paths[i]['rect']
        return (box.y0+box.y1)/2
    # Open and filled triangles in Fig. 2c; axis ticks at 0.1,0.2,0.3,0.4.
    scale,base=np.polyfit(np.arange(1,5)/10,[ym(i) for i in range(90,94)],1)
    groups=[[i for i in range(start,end) if paths[i]["type"] in ("s","fs")]
            for start,end in [(98,124),(138,163),(163,189)]]
    assert all(len(g)==len(ROUNDS) for g in groups)
    markers=(np.array([[ym(i) for i in g] for g in groups])-base)/scale
    residual=min(np.max(abs(markers[list(order)]-by_patch/N)) for order in permutations(range(3)))
    assert residual < 6e-6
    # Fig. 2d: rate in % with axis ticks at 1.0,1.5,2.0.
    sy,y0=np.polyfit([1,1.5,2],[ym(i) for i in (56,57,58)],1)
    observed=(np.array([ym(i) for i in (67,69,71)])-y0)/sy
    expected=rate(by_patch)
    diff=max(abs(np.sort(expected)-np.sort(observed)))
    assert diff<0.00003
    print('Maximum discrepancy in the 39 plotted shot probabilities',residual)
    print('Maximum per-patch rate discrepancy, percentage points',diff)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('paper',type=Path)
    p.add_argument('results',type=Path)
    args=p.parse_args()
    main(args.paper,args.results)
