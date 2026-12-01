"""Hold the first six sheets fixed and search the last two with PackingSolver."""
import argparse
import csv
import io
from pathlib import Path

import packingsolver.rectangleguillotine as g
from verify import archive, read_baseline

ROOT = Path(__file__).resolve().parent


def read_file(dataset, name):
    path, = [p for p in dataset.namelist() if Path(p).name == name]
    return list(csv.DictReader(io.StringIO(dataset.read(path).decode('utf-8-sig')), delimiter=';'))


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('--seconds', type=float, default=55)
    seconds = args.parse_args().seconds
    rows = list(csv.DictReader(io.StringIO(read_baseline())))
    fixed = [r for r in rows if int(r['PLATE_ID']) < 6]
    ids = sorted(int(r['TYPE']) for r in rows if int(r['PLATE_ID']) >= 6 and int(r['TYPE']) >= 0)
    with archive('dataset_X.zip') as dataset:
        items = read_file(dataset,'X2_batch.csv')
        defects = read_file(dataset,'X2_defects.csv')
    model = g.InstanceBuilder()
    model.set_roadef2018()
    model.set_objective(g.Objective.BinPackingWithLeftovers)
    for plate in [6,7]:
        slot = model.add_bin_type(6000,3210,copies=1,copies_min=1)
        for d in defects:
            if int(d['PLATE_ID']) == plate:
                model.add_defect(slot,*(int(float(d[k])) for k in ('X','Y','WIDTH','HEIGHT')))
    stacks = {}
    for item_id in ids:
        item = items[item_id]
        model.add_item_type(int(item['LENGTH_ITEM']), int(item['WIDTH_ITEM']), stack_id=stacks.setdefault(item['STACK'],len(stacks)))
    params = g.OptimizeParameters()
    params.time_limit = seconds
    params.verbosity_level = 0
    params.use_tree_search = True
    instance = model.build()
    result = g.optimize(instance,params)
    solution = result.solution
    if not solution.full() or solution.number_of_bins() != 2:
        raise RuntimeError('The search did not return a complete two-sheet layout in the time limit')
    buffer = io.StringIO()
    solution.write(buffer)
    index_offset = len(fixed)
    searched = []
    for row in csv.DictReader(io.StringIO(buffer.getvalue())):
        if int(row['TYPE']) == -4: continue
        row.pop('COPIES',None)
        row['PLATE_ID'] = int(row['PLATE_ID'])+6
        row['NODE_ID'] = int(row['NODE_ID'])+index_offset
        if row['PARENT']: row['PARENT'] = int(row['PARENT'])+index_offset
        if not row['PARENT']:
            # PackingSolver numbers its bin roots; ROADEF X2 uses the branch type.
            row['TYPE'] = -2
        elif int(row['TYPE']) >= 0:
            row['TYPE'] = ids[int(row['TYPE'])]
        searched.append(row)
    target = ROOT/'rerun.csv'
    with target.open('w', newline='') as f:
        out = csv.DictWriter(f,fieldnames=list(fixed[0]),delimiter=';',lineterminator='\n')
        out.writeheader()
        out.writerows(fixed+searched)
    print(f'Saved {target.name}; last-sheet reusable strip is {next(r["WIDTH"] for r in searched if str(r["TYPE"]) == "-3")} mm.')


if __name__ == '__main__':
    main()
