"""Simultaneous confidence intervals for held-out means of the adjacent-pair statistics."""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def interval(histogram, alpha):
    # X is the adjacent-pair dot product divided by 72, hence -1/2 <= X <= 1/2.
    # For independent X_i, E prod(1+u(X_i-m)) <= 1 at m = mean_i E X_i, by AM-GM.
    # Use u=+1 and -1; Markov gives each one-sided bound.
    bins = [((j-36)/72, count) for j, count in enumerate(histogram) if count]
    threshold = math.log(1/alpha)
    def bound(direction):
        lo,hi=-.5,.5
        for _ in range(55):
            m=(lo+hi)/2
            log_product = sum(n*math.log1p(direction*(x-m)) for x,n in bins)
            if (log_product>threshold) == (direction>0):
                lo=m
            else:
                hi=m
        # Outward endpoint for numerical bisection.
        return lo if direction>0 else hi
    return bound(+1),bound(-1)


def summarize(table):
    output={}
    for calibration in ['traditional_calibration','traditional_calibration_and_rl_fine_tuning']:
        for basis in ['X','Z']:
            rows=[r for k,r in table.items() if k.startswith(calibration+'/'+basis+'/') and 'same_cov' in r]
            assert len(rows)==5
            histogram=[sum(r['pair_score_histogram'][j] for r in rows) for j in range(73)]
            assert sum(histogram)==25000
            mean=sum((j-36)*n for j,n in enumerate(histogram))/72/sum(histogram)
            output[calibration + '/' + basis] = dict(mean=mean, interval=interval(histogram,0.05/8))
    return output


if __name__=='__main__':
    table=json.loads((HERE/'result.json').read_bytes())
    assert len(table)==44 and sum(v['location_counts']['locations'] for v in table.values())==1669008
    assert all(v['location_counts']['separation_ticks']==94 and not v['location_counts']['touch_both'] for v in table.values())
    summary=summarize(table)
    assert all(-.00069 < v['interval'][0] < 0 < v['interval'][1] < .00069 for v in summary.values())
    print(json.dumps(summary,indent=2))
