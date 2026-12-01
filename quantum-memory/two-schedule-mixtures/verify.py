"""Check the BB90 two-parent exclusion. Python 3.10+; no external packages."""

from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import gzip
import json


HERE = Path(__file__).resolve().parent
UPSTREAM_HASH = '26d63954b449e2c96b16fa5b3d45631e3e9b6059c96d2ee31656bed370cafd1a'


def require(test, message):
    if not test:
        raise ValueError(message)


def translate(check, dx, dy):
    sector, point = divmod(check, 45)
    x, y = divmod(point, 3)
    return 45*sector + 3*((x+dx) % 15) + (y+dy) % 3


def supports():
    a = [(9,0),(0,1),(0,2)]
    b = [(0,0),(2,0),(7,0)]
    rows = []
    for check in range(90):
        sector, point = divmod(check, 45)
        sides, sign = ([a,b],1) if sector == 0 else ([b,a],-1)
        rows.append([45*side+translate(point, sign*dx, sign*dy)
                     for side, terms in enumerate(sides) for dx,dy in terms])
    return rows


def local_rules(rows):
    wires = defaultdict(list)
    for c, row in enumerate(rows):
        for k,q in enumerate(row):
            wires[q].append((c,k))
    require(len(wires) == 90 and all(len(edges)==6 for edges in wires.values()), 'bad data degree')
    overlaps = defaultdict(list)
    for edges in wires.values():
        for (c,i),(d,j) in combinations(edges,2):
            overlaps[c,d].append((i,j))
    patterns = defaultdict(list)
    for (c,d), shared in overlaps.items():
        patterns[c//45,d//45,tuple(sorted(shared))].append((c,d))
    return patterns


def pair_ok(row, other, mixed, shared):
    pairs = [(row[i],other[j]) for i,j in shared]
    return all(a!=b for a,b in pairs) and (not mixed or sum(a<b for a,b in pairs)%2==0)


def make_catalogue(rows, parent):
    groups = local_rules(rows)
    table = {}
    for p in parent:
        for q in parent:
            flags = []
            for a,b,shared in groups:
                flags.append(pair_ok(parent[p][a],parent[q][b],a!=b,shared))
            table[p,q] = tuple(flags)
        require(all(table[p,p]), 'upstream uniform schedule is illegal')

    @lru_cache(None)
    def components(ok01,ok10):
        # Bitset transitive closure of the implication graph. An edge c->d
        # means c=1 forces d=1.
        reach = [1<<i for i in range(90)]
        edges = []
        for pairs,forward_ok,reverse_ok in zip(groups.values(),ok01,ok10):
            for c,d in pairs:
                if not forward_ok:
                    reach[d] |= 1<<c
                    edges.append((d,c))
                if not reverse_ok:
                    reach[c] |= 1<<d
                    edges.append((c,d))
        for k,r in enumerate(reach):
            bit=1<<k
            for i,v in enumerate(reach):
                if v&bit: reach[i]=v|r
        comp=tuple(min(j for j in range(90) if reach[i]&(1<<j) and reach[j]&(1<<i)) for i in range(90))
        independent=all(comp[c]==comp[d] for c,d in edges)
        return comp,independent

    selected = {}
    histogram = Counter()
    orders={p:tuple(tuple(sorted(range(6), key=row.__getitem__)) for row in fields) for p,fields in parent.items()}
    for p,q in combinations(parent,2):
        comp,independent=components(table[p,q],table[q,p])
        different=tuple(left!=right for left,right in zip(orders[p],orders[q]))
        forced = sum(all(not different[c//45] or comp[c]==comp[translate(c,x,y)] for c in range(90))
                     for x in range(15) for y in range(3))
        histogram[forced]+=1
        if forced!=1:continue
        require(independent and len(set(comp[:45]))==len(set(comp[45:]))==len(set(comp))==45,
                '45 freely chosen matched components expected')
        require(all(different),'each component must change timing orders in both sectors')
        selected[p,q]=comp
    return selected,histogram


def mask(qubits):
    m=0
    for q in qubits:m^=1<<q
    return m


def in_span(data, stab):
    pivots={}
    for v in stab:
        while v and v.bit_length() in pivots:v^=pivots[v.bit_length()]
        if v:pivots[v.bit_length()]=v
    while data and data.bit_length() in pivots:data^=pivots[data.bit_length()]
    return not data


def check_faults(rows, parent_pair, comp, anchor_value, branch):
    events=branch['faults']
    require(len(events)==9 and len({tuple(e) for e in events})==9,'nine distinct listed faults required')
    basis=branch['basis']
    require(basis in ('X','Z'),'memory basis')
    q0=events[0][0]
    hook_sector, anc_start = (0,135) if basis=='Z' else (1,90)
    hook=45*hook_sector + q0-anc_start
    require(0<=q0-anc_start<45 and comp[hook]==comp[0],'hook not in fixed component')
    tick=events[0][1]
    require(0<=tick<=6 and all(0<=q<90 and -1<=t<=6 for q,t in events[1:]),'invalid fault')
    ticks=parent_pair[anchor_value][hook_sector]
    # A memory-conjugate Pauli on the hook ancilla propagates to the data
    # only at the hook gates still ahead. Each other injected data Pauli
    # propagates to every opposite-type check touching it at a later tick.
    effects = events[1:] + [(q,t) for q,t in zip(rows[hook],ticks) if t>tick]
    final=mask(q for q,t in effects)
    other=1-hook_sector
    for c in range(45*other,45*other+45):
        require((mask(rows[c])&final).bit_count()%2==0,'nonzero final data syndrome')
        for label in ([anchor_value] if comp[c]==comp[0] else [0,1]):
            observed=dict(zip(rows[c],parent_pair[label][other]))
            require(sum(q in observed and t<observed[q] for q,t in effects)%2==0,
                    f'check {c} fires for label {label}')
    stabilizers=[mask(rows[c]) for c in range(45*hook_sector,45*hook_sector+45)]
    require(not in_span(final,stabilizers),'trivial final logical')


def main():
    raw=gzip.decompress((HERE/'bb90-uniform.json.gz').read_bytes())
    require(sha256(raw).hexdigest()==UPSTREAM_HASH,'upstream input differs')
    all_rows=json.loads(raw)['rows']
    parent={i:(r['px'],r['pz']) for i,r in enumerate(all_rows) if min(r['X'][0],r['Z'][0])==9}
    require(len(all_rows)==8496 and len(parent)==160,'unexpected parent catalog')
    rows=supports()
    selected,histogram=make_catalogue(rows,parent)
    print('Uniform parents:',len(parent),'unordered pairs:',sum(histogram.values()),flush=True)
    print('Pair counts by size of forced translation subgroup:',dict(sorted(histogram.items())),flush=True)
    certificates=json.loads((HERE/'faults.json').read_text())
    require(len(certificates)==len(selected)==48,'unexpected family count')
    covered=set()
    for block in certificates:
        p,q=block['parents']; require((p,q) in selected and (p,q) not in covered,'unexpected pair')
        require(len(block['branches'])==2,'one witness for each anchor value required')
        for value,proof in enumerate(block['branches']):
            check_faults(rows,[parent[p],parent[q]],selected[p,q],value,proof)
        covered.add((p,q))
    require(covered==set(selected),'some selected pairs lack certificates')
    print('Checked 96 physical nine-fault witnesses for 48 families of 2^45 masks each.')
    signatures={tuple(tuple(sorted((tuple(parent[p][sector]),tuple(parent[q][sector]))))
                      for sector in range(2)) for p,q in covered}
    endpoints={tuple(tuple(row) for row in parent[i]) for pair in covered for i in pair}
    require(len(signatures)==len(covered) and len(endpoints)==64,'overlap counts differ')
    distinct=len(signatures)*((1<<45)-2)+len(endpoints)
    print(f'Distinct exact-tick schedules: {distinct:,} (before physical or lattice symmetries).')


if __name__=='__main__':main()
