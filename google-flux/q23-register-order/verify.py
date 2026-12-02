"""Replay the 36 insertion tests and recompute all reported held-out errors."""
import json, math
from pathlib import Path
data=json.loads((Path(__file__).resolve().parent/'slots.json').read_bytes())
for r in data:
    passing=[]
    for slot,v in r['initial'].items():
        if min(v['real_accepted'],v['imag_accepted'])>4200 and v['real_zz']>.75 and abs(v['imag_zz'])<.2:
            passing.append(int(slot))
    assert (passing==[25] and r['declared_slot']==30) if r['qubit']==23 else r['declared_slot'] in passing
    for slot,ref in r['nonzero_rmse'].items():
        rows=[x for x in r['rows'] if x['step']>0]
        rmse=math.sqrt(sum((x['estimate'][slot]-x['reference'])**2 for x in rows)/len(rows))
        assert len(rows)==9 and abs(rmse-ref)<1e-12
    print(r['member'],'passing slots:',passing,'held-out RMS:',r['nonzero_rmse'])
