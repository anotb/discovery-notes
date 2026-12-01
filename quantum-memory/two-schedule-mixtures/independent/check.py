"""Independent Boolean-census and all-assignments Pauli-witness checker for BB90."""

from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import json
import gzip

import numpy as np

ROOT = Path(__file__).resolve().parent
DATA = ROOT.parent / 'bb90-uniform.json.gz'
WITNESSES = ROOT.parent / 'faults.json'
CELL = tuple(product(range(15), range(3)))
ZERO = (0, 0)
A = ((9, 0), (0, 1), (0, 2))
B = ((0, 0), (2, 0), (7, 0))


def add(x, y):
    return (x[0] + y[0]) % 15, (x[1] + y[1]) % 3


def minus(x):
    return -x[0] % 15, -x[1] % 3


def support(family, where):
    ids = []
    sides = (A, B) if family == 0 else (B, A)
    for side, terms in enumerate(sides):
        for shift in terms:
            point = add(where, shift if family == 0 else minus(shift))
            ids.append(45 * side + CELL.index(point))
    return ids


def local_implications(parents):
    # A forbidden source=1,target=0 induces a positive implication.
    # Every ordered displacement is included, hence opposite inequalities
    # need no separate construction.
    keys = []
    values = []
    for s, t, delta in product(range(2), range(2), CELL):
        if s == t and delta == ZERO:
            continue
        x, y = support(s, ZERO), support(t, delta)
        common = set(x) & set(y)
        if not common:
            continue
        xx, yy = [x.index(q) for q in sorted(common)], [y.index(q) for q in sorted(common)]
        up = parents[:, s, xx]
        down = parents[:, t, yy]
        # Derive incompatibilities for all potential (source parent, target parent) pairs.
        collision = np.any(up[:,None,:] == down[None,:,:], axis=2)
        wrong = np.zeros_like(collision)
        if s != t:
            wrong = np.sum(up[:,None,:] < down[None,:,:], axis=2) % 2 != 0
        bad = collision | wrong
        assert not np.any(bad.diagonal())
        keys.append((s,t,delta))
        values.append(bad)
    return keys, np.array(values)


@lru_cache(None)
def subgroup(generators):
    group = {ZERO}
    for generator in generators:
        point, cycle = generator, {ZERO}
        while point not in cycle:
            cycle.add(point)
            point = add(point, generator)
        group = {add(x,y) for x in group for y in cycle}
    return frozenset(group)


def classify_edges(implications):
    directed = defaultdict(list)
    for s,t,delta in implications:
        directed[s,t].append(delta)
    h0 = directed[0,0]
    h1 = directed[1,1]
    plus = directed[0,1]
    back = directed[1,0]
    if plus and back:
        # A path returning to its source type is built from same-type moves
        # and consecutive alternating-type moves. The finite torus turns each
        # such move into an invertible translation by traversing its cycle.
        H = subgroup(tuple(sorted(set(h0 + h1 + [add(x, y) for x in plus for y in back]))))
        regs = [H,H]
    else:
        regs = [subgroup(tuple(h0)),subgroup(tuple(h1))]
    match = None
    if set(plus) and len(set(plus)) == 1 and set(back) == {minus(plus[0])} and not h0 and not h1:
        match = plus[0]
    return regs, match


def census():
    raw = gzip.decompress(DATA.read_bytes())
    assert sha256(raw).hexdigest() == '26d63954b449e2c96b16fa5b3d45631e3e9b6059c96d2ee31656bed370cafd1a'
    rows = json.loads(raw)['rows']
    ids = [i for i,r in enumerate(rows) if min(r['X'][0],r['Z'][0]) == 9]
    P = np.array([[rows[i]['px'],rows[i]['pz']] for i in ids])
    assert len(ids) == 160
    assert all(len(set(row.tolist())) == 6 and set(row) <= set(range(7)) for parent in P for row in parent)
    order = np.argsort(P, axis=2)
    keys, tables = local_implications(P)
    packed = np.packbits(tables, axis=0)
    stats = Counter()
    table = {}
    families = {}
    for lo,hi in combinations(range(len(ids)),2):
        pattern = packed[:,hi,lo].tobytes()
        if pattern not in table:
            T = [key for key,bad in zip(keys,tables[:,hi,lo]) if bad]
            table[pattern] = classify_edges(T)
        (hx,hz), mate = table[pattern]
        changes = np.any(order[lo] != order[hi], axis=1)
        period = (hx if changes[0] else set(CELL)) & (hz if changes[1] else set(CELL))
        flags = int(changes[0]) + 2 * int(changes[1])
        stats[flags,len(period)] += 1
        if len(period)==1:
            assert mate is not None and flags == 3
            families[ids[lo],ids[hi]] = (P[[lo,hi]], mate)
    return families, stats


def bitword(Q):
    ret = 0
    for q in Q:
        ret ^= 1 << q
    return ret


def row_reduce(vectors):
    rows = {}
    for value in vectors:
        while value:
            k = value.bit_length()-1
            if k not in rows:
                rows[k] = value
                break
            value ^= rows[k]
    return rows


def in_rowspace(value, basis):
    while value:
        k = value.bit_length()-1
        if k not in basis:
            return False
        value ^= basis[k]
    return True


def aperiodic_masks():
    # List all subgroups on the finite torus by adjoining one generator at
    # a time. The number of binary labelings fixed by H is 2^(45/|H|).
    # Remove labelings fixed by larger subgroups for an exact-stabilizer count.
    groups = {frozenset({ZERO})}
    pending = list(groups)
    while pending:
        H = pending.pop()
        for p in CELL:
            if p in H:
                continue
            larger = frozenset(add(x, y) for x in H for y in subgroup((p,)))
            if larger not in groups:
                groups.add(larger)
                pending.append(larger)
    exact = {}
    for H in sorted(groups,key=len,reverse=True):
        exact[H] = (1 << (45//len(H))) - sum(v for K,v in exact.items() if H<K)
    assert len(groups)==12 and sum(exact.values())==(1<<45)
    return exact[frozenset({ZERO})]


def universal_replay(P,mate,b,w,xy,stab):
    # An elementary X ancilla error acts only on later CNOT targets. Existing
    # X data errors propagate into Z-check targets, which never send X back.
    # This covers all actual witnesses in the file, without using the logical
    # support list as an oracle or assuming a prefix is physically a suffix.
    assert w['basis'] == 'Z'
    faults = [tuple(x) for x in w['faults']]
    assert len(faults)==len(set(faults))==9
    anc = [(q,time) for q,time in faults if q>=90]
    assert len(anc)==1 and anc[0][0]==135 and anc[0][1] in P[b,0]
    times = [[] for _ in range(90)]
    for q,time in faults:
        assert -1 <= time <= 6
        if q<90:
            assert q>=0
            times[q].append(time)
    for q,layer in zip(xy[0][0],P[b,0]):
        if layer>anc[0][1]:
            times[q].append(int(layer))
    final = bitword(q for q,ts in enumerate(times) if len(ts)%2)
    assert all((final&s).bit_count()%2 == 0 for s in stab[1])
    assert not in_rowspace(final,stab[0])
    labels_checked=0
    for position,neighbours in zip(CELL,xy[1]):
        # For Z check at cell k, its label equals X(k-mate). Only if k=mate
        # does anchoring X(0) restrict it. Other Z checks may be checked
        # separately because an X error never propagates between Z checks.
        for choose in ([b] if position==mate else [0,1]):
            err = sum(time < layer for q,layer in zip(neighbours,P[choose,1]) for time in times[q]) % 2
            assert err==0, ('first nonzero readout', b,position,choose)
            labels_checked+=1
    return labels_checked


def main():
    families,stats = census()
    cert = json.loads(WITNESSES.read_bytes())
    assert len(families)==len(cert)==48 and set(families)=={tuple(x['parents']) for x in cert}
    xy = [[support(k,p) for p in CELL] for k in range(2)]
    stab = (row_reduce([bitword(row) for row in xy[0]]), [bitword(row) for row in xy[1]])
    assert len(stab[0])==len(row_reduce(stab[1]))==41
    signatures, endpoints, branches = set(),set(),0
    checks=0
    for rec in cert:
        pair = tuple(rec['parents'])
        P,mate = families[pair]
        endpoints.update(pair)
        signatures.add(tuple(tuple(sorted(tuple(p[k]) for p in P)) for k in (0,1)))
        for bit in (0,1):
            checks += universal_replay(P,mate,bit,rec['branches'][bit],xy,stab)
            branches += 1
    assert len(signatures)==len(families)
    aperiodic = aperiodic_masks() * len(families)
    assert aperiodic%45 == 0
    summary={'upstream_sha256':sha256(gzip.decompress(DATA.read_bytes())).hexdigest(),
             'certificate_sha256':sha256(WITNESSES.read_bytes()).hexdigest(),
             'order_change_bits_common_forced_period_size':{str(k):v for k,v in sorted(stats.items())},
             'families':len(families),'branches':branches,'local_readout_cases':checks,
             'distinct_parent_row_pair_signatures':len(signatures),'distinct_uniform_endpoints':len(endpoints),
             'nonuniform_literal_schedules':len(families)*((1<<45)-2),
             'all_distinct_literal_schedules':len(families)*((1<<45)-2)+len(endpoints),
             'translation_aperiodic_literal_schedules':aperiodic,
             'aperiodic_classes_modulo_translations_only':aperiodic//45}
    print(json.dumps(summary,indent=2))
    (ROOT/'result.json').write_text(json.dumps(summary,indent=2)+'\n')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with normal Python so the certificate assertions are enabled.')
    main()
