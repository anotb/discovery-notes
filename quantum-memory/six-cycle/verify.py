"""Rebuild the six-cycle Stim memory and enumerate all minimum merged fault sets."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch


HERE = Path(__file__).resolve().parent
UPSTREAM = 'b03ec2d4077f287f89f97b5c2c16ce5ce17c2c58'


def torus_permutation(dx, dy):
    return [((i // 3 + dx) % 15) * 3 + (i % 3 + dy) % 3 for i in range(45)]


def gate_supports(cfg, bb):
    assert set(cfg) == {'instance', 'sx', 'sz'} and cfg['instance'] == 'bb90-d7'
    (_, m), a, b = bb.DEFS['bb90'][0]
    groups = []
    occupied = set()
    for basis in ('sx', 'sz'):
        assert len(cfg[basis]) == 45
        group = []
        for check, ticks in enumerate(cfg[basis]):
            assert len(set(ticks)) == len(ticks) == 6
            assert all(type(t) is int and 0 <= t <= 6 for t in ticks)
            x, y = divmod(check, m)
            sign = 1 if basis == 'sx' else -1
            left, right = (a, b) if basis == 'sx' else (b, a)
            targets = [side * 45 + ((x + sign * i) % 15) * m + (y + sign * j) % m
                       for side, terms in enumerate((left, right)) for i, j in terms]
            gates = sorted(zip(ticks, targets))
            assert occupied.isdisjoint(gates)
            occupied.update(gates)
            group.append(gates)
        groups.append(group)
    return groups[0], groups[1], 45


def sector(sched, basis, bb, problem, path):
    with patch.object(bb, 'supports', return_value=gate_supports(sched, bb)):
        bb.build('bb90', basis, 6).to_file(path)
    full = problem.load_dem_problem(str(path))
    memory = problem.sector_problem(full)
    assert problem.sector_is_exact(full, memory)
    assert (memory.nrows, memory.nobs, memory.ncols) == (315, 8, 2790)
    return memory


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('tropidist', type=Path)
    ap.add_argument('--schedule', type=Path, default=HERE / 'schedule.json')
    ap.add_argument('--direct', action='store_true', help='Search each submitted matrix with every column as an anchor')
    ap.add_argument('--seconds', type=float, default=0, help='Limit each sector search; zero allows it to finish')
    args = ap.parse_args()
    checkout = args.tropidist.resolve()
    revision = subprocess.check_output(['git', '-C', str(checkout), 'rev-parse', 'HEAD'], text=True).strip()
    if revision != UPSTREAM:
        raise ValueError(f'Expected tropidist {UPSTREAM}, found {revision}')
    sys.path[:0] = [str(checkout), str(checkout / 'papers')]
    import bb6_depth7 as bb
    from cdist import problem, search, symmetry
    from cdist.lift import expand_orbits
    from run_parallel import row_perms

    raw = args.schedule.read_bytes()
    cfg = json.loads(raw)
    perms = [] if args.direct else [torus_permutation(x, y) for x in range(0, 15, 3) for y in range(3) if (x, y) != (0, 0)]
    answer = {'sha256': hashlib.sha256(raw).hexdigest(), 'rounds': 6, 'tropidist': revision,
              'method': 'direct' if args.direct else 'translated-superset', 'sectors': {}}
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / 'memory.stim'
        for basis in 'XZ':
            original = sector(cfg, basis, bb, problem, path)
            members = set(zip(original.h, original.l))
            columns = set(members)
            for perm in perms:
                translated = dict(instance='bb90-d7', **{s: [cfg[s][i] for i in perm] for s in ('sx', 'sz')})
                q = sector(translated, basis, bb, problem, path)
                columns.update(zip(q.h, q.l))
            columns = sorted(columns)
            q = problem.Problem('BB90', original.nrows, original.nobs, [h for h, _ in columns],
                                [l for _, l in columns], original.row_meta)
            sym = symmetry.from_row_perms(q, row_perms(q, perms))
            assert sym['ok'] and len(sym['colmaps']) == len(perms)
            runner = search.Searcher(q, rank=sym['rank'], anchors=sym['anchors'])
            table = search.Table(q, 2)
            runner.add_table(table, exact=True)
            try:
                result = runner.search(9, enum_all=True, exclusions=False, cover=True,
                                       time_limit=args.seconds, sol_cap=100000)
            finally:
                table.free()
            if not result['solutions_complete'] or result['best'] != 9:
                raise RuntimeError(f"{basis} search {result['status']}, lowest weight {result['best']}")
            all_sets = expand_orbits(set(result['solutions']), sym['colmaps'])
            assert all(len(s) == 9 and search.verify(q, s) for s in all_sets)
            allowed = {i for i, c in enumerate(columns) if c in members}
            count = sum(allowed.issuperset(s) for s in all_sets)
            assert count > 0
            answer['sectors'][basis] = {'d': 9, 'weight9': count, 'columns': original.ncols,
                                        'searched_columns': q.ncols, 'anchors': len(sym['anchors'])}
            print(f'{basis}: {count} minimum fault sets', file=sys.stderr, flush=True)
    answer['n'] = sum(v['weight9'] for v in answer['sectors'].values())
    answer['d'] = 9
    print(json.dumps(answer, indent=2))


if __name__ == '__main__':
    main()
