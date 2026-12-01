"""Repack the right edge of the first sheet jointly with the final sheet on X2."""
import argparse
import csv
import hashlib
import io
from pathlib import Path
from urllib.request import urlopen

import packingsolver.rectangleguillotine as g
from search import read_file
from verify import archive

STAGE_ONE = 'https://raw.githubusercontent.com/anotb/packingsolver/65a9110f7f90b69dfc595817f476803d088bc425/data/rectangle_solutions/roadef2018/X2_solution.csv'
STAGE_HASH = '984159aeaab5b4bfeb08aaf85f6447e1ad57e576941a9f3370723dfc72d22cb9'


def fetch(url, expected):
    with urlopen(url, timeout=60) as response:
        data = response.read()
    if hashlib.sha256(data).hexdigest() != expected:
        raise RuntimeError(f'Unexpected source digest for {url}')
    return data


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--seconds', type=float, default=9)
    cli.add_argument('--output', type=Path, default=Path('stage2-rerun.csv'))
    args = cli.parse_args()
    rows = list(csv.DictReader(io.StringIO(fetch(STAGE_ONE,STAGE_HASH).decode('ascii'))))
    with archive('dataset_X.zip') as inputs:
        items = read_file(inputs, 'X2_batch.csv')
        defects = read_file(inputs, 'X2_defects.csv')

    # X2 has no cross-piece stack dependencies. Preserve the first 4,515 mm
    # of sheet 1 and every piece on sheets 2–7, then pool the remaining items.
    origins = {0:4515, 7:0}
    fixed, active = [], []
    for row in rows:
        plate = int(row['PLATE_ID'])
        if plate in origins and int(row['CUT']) > 0 and int(row['X']) >= origins[plate]:
            if int(row['TYPE']) >= 0: active.append(int(row['TYPE']))
        else:
            fixed.append(dict(row))
    active.sort()
    if len(active) != 37: raise RuntimeError('Unexpected number of movable pieces')

    model = g.InstanceBuilder()
    model.set_roadef2018()
    model.set_objective(g.Objective.BinPackingWithLeftovers)
    for plate, left in origins.items():
        slot = model.add_bin_type(6000-left,3210,copies=1,copies_min=1)
        for d in defects:
            x,y,w,h = [int(float(d[k])) for k in ('X','Y','WIDTH','HEIGHT')]
            if int(d['PLATE_ID'])==plate and x+w>left:
                if x<left: raise RuntimeError('Frozen boundary overlaps a defect')
                model.add_defect(slot,x-left,y,w,h)
    for i,item_id in enumerate(active):
        row = items[item_id]
        model.add_item_type(int(row['LENGTH_ITEM']), int(row['WIDTH_ITEM']), stack_id=i)
    params = g.OptimizeParameters()
    params.time_limit = args.seconds
    params.verbosity_level = 0
    params.use_tree_search = True
    instance = model.build()
    result = g.optimize(instance, params)
    solution = result.solution
    if not solution.full() or solution.number_of_bins()!=2:
        raise RuntimeError('Search did not produce a complete two-sheet plan')
    data = io.StringIO()
    solution.write(data)

    roots = {int(r['PLATE_ID']):r['NODE_ID'] for r in fixed if r['CUT']=='0'}
    local_parents = {}
    revised = []
    for r in csv.DictReader(io.StringIO(data.getvalue())):
        if int(r['TYPE'])==-4: continue
        plate = [0,7][int(r['PLATE_ID'])]
        key = r['NODE_ID']
        if int(r['CUT'])==0:
            local_parents[key]=roots[plate]
            continue
        r.pop('COPIES',None)
        r['PARENT'] = local_parents[r['PARENT']]
        r['NODE_ID'] = local_parents[key] = 'new'+key
        r['PLATE_ID'] = plate
        r['X'] = int(r['X'])+origins[plate]
        if int(r['TYPE'])>=0: r['TYPE']=active[int(r['TYPE'])]
        revised.append(r)
    merged = sorted(fixed+revised,key=lambda r:int(r['PLATE_ID']))
    ids = {r['NODE_ID']:i for i,r in enumerate(merged)}
    for i,row in enumerate(merged):
        if row['PARENT']!='': row['PARENT']=ids[row['PARENT']]
        row['NODE_ID']=i
    with args.output.open('w', encoding='ascii',newline='') as handle:
        out=csv.DictWriter(handle,fieldnames=list(rows[0]),delimiter=';',lineterminator='\n')
        out.writeheader()
        out.writerows(merged)
    residual, = [int(r['WIDTH']) for r in merged if str(r['TYPE'])=='-3']
    print(f'{args.output}: reusable strip {residual} mm, {len(active)} repacked pieces')


if __name__=='__main__':
    main()
