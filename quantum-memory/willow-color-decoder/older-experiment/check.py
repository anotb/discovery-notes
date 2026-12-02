"""Check every logical call in the 120-run archive, using the standard library."""
from collections import Counter, defaultdict
import gzip
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def flags(code):
    return [(code >> bit) & 1 for bit in range(6)]


def verify():
    rows = json.loads((HERE/'counts.json').read_text())
    calls = gzip.decompress((HERE/'calls.bin.gz').read_bytes())
    assert len(rows)==120 and len(calls)==6_000_000
    grouped = defaultdict(Counter)
    offset = 0
    for row in rows:
        run = row['run']
        dataset, distance, basis, duration = run.split('/')
        assert distance=='d5' and row['shots']==50_000
        buf = calls[offset:offset+row['shots']]
        offset += len(buf)
        assert hashlib.sha256(buf).hexdigest()==row['sha256']
        tally = Counter()
        for code,n in Counter(buf).items():
            assert 0<=code<64
            truth,a,b,neural,flip,other = flags(code)
            assert not flip or a!=b
            hybrid = a^flip
            for key,val in [('shots',1),('calibrated',a!=truth),('hybrid',hybrid!=truth),
                            ('si',b!=truth),('neural',neural!=truth),('disagreed',a!=b),
                            ('rescues',(a!=truth and hybrid==truth)),
                            ('regressions',(a==truth and hybrid!=truth))]:
                tally[key] += n * val
            if row['external_neural']:
                tally['external_shots'] += n
                tally['external_neural'] += n*(other!=truth)
            else: assert other==0
        for k in ('shots','calibrated','hybrid','si','neural','disagreed','rescues','regressions'):
            assert row[k]==tally[k]
        net = tally['rescues']-tally['regressions']
        assert net==tally['calibrated']-tally['hybrid']
        tally['net']=net
        tally['positive_runs']=int(net>0)
        tally['negative_runs']=int(net<0)
        for key in (('all',dataset,basis) if (basis=='X' and int(duration[1:])==3)
                    else ('all',dataset,basis,'without_X_r03')):
            grouped[key].update(tally)
    assert offset==len(calls)
    target = grouped['all']
    assert (target['calibrated'],target['hybrid'],target['neural'],target['positive_runs'])==(1103626,1092682,1024353,117)
    assert target['external_shots']==1_500_000
    for key,tally in sorted(grouped.items()):
        print(key, dict(tally))


if __name__=='__main__':
    verify()
