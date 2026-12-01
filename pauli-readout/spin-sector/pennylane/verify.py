"""Verify 21 native local readout settings and exclude a cover with 20."""
from collections import defaultdict
from functools import reduce
import gzip
import hashlib
import json
from operator import or_
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
def require(test, message):
    if not test:
        raise ValueError(message)


def members(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def masks(word):
    return tuple(sum(1 << j for j, ch in enumerate(word) if ch in chars) for chars in ('XY', 'ZY'))


def setting_id(word):
    require(len(word) == 12 and set(word) <= set('XYZ'), 'Invalid 12-wire setting')
    return sum('XYZ'.index(c) * 3**j for j, c in enumerate(word))


class Sector:
    def __init__(self):
        self.states = [v for v in range(4096) if (v & 0x555).bit_count() == 2 and (v & 0xaaa).bit_count() == 2]
        require(len(self.states) == 225, 'Invalid sector')
        character = [sum(((v >> j) & 1) << i for i, v in enumerate(self.states)) for j in range(12)]
        self.phase = [0] * 4096
        for z in range(1,4096):
            bit = z & -z
            self.phase[z] = self.phase[z ^ bit] ^ character[bit.bit_length()-1]
        self.domain = {}
        states = set(self.states)
        for x in range(4096):
            self.domain[x] = sum(1 << i for i, v in enumerate(self.states) if (v ^ x) in states)

    def signed_key(self, x, z):
        domain = self.domain[x]
        if not domain:
            return None, 0
        signs = self.phase[z] & domain
        # The actual matrix phase on a valid input v is i^#Y (-1)^(z·v).
        # Fix first nonzero matrix element to +1 or +i. Keep its real sign separately.
        first_negative = bool(signs & (domain & -domain))
        phase = ((x & z).bit_count() + 2*first_negative) % 4
        sign = -1 if phase >= 2 else 1
        return (x, phase % 2, signs ^ (domain if first_negative else 0)), sign

def incidence(words, packet):
    sector = Sector()
    require(len(words) == len(set(words)) == 631 and 'I'*12 in words, 'Invalid source support')
    require(all(len(w) == 12 and set(w) <= set('IXYZ') for w in words), 'Invalid source support word')
    required = {sector.signed_key(*masks(w))[0] for w in words if w != 'I'*12}
    require(None not in required and (0,0,0) not in required, 'Unexpected constant or zero projection of a source observable')
    require(all(len(w) == 12 and set(w) <= set('IXYZ') for w in packet['indexed_class_words']), 'Invalid projected representative')
    keys = [sector.signed_key(*masks(w))[0] for w in packet['indexed_class_words']]
    require(len(keys) == len(set(keys)) == 285 and set(keys) == required, 'Projected classes differ from the full source support')
    indices = {k:i for i,k in enumerate(keys)}
    nsettings = 3**12
    codes = np.arange(nsettings, dtype=np.int32)
    planes = [[int.from_bytes(np.packbits((codes // 3**j) % 3 == a, bitorder='little').tobytes(),'little')
               for a in range(3)] for j in range(12)]
    acceptable = [0] * len(keys)
    universe = (1 << nsettings) - 1
    for x in {k[0] for k in keys}:
        # Equal nonzero projected Paulis must connect the same ordered pairs of
        # basis states, hence have the same flip mask x. Every possible z is tested.
        for z in range(4096):
            idx = indices.get(sector.signed_key(x,z)[0])
            if idx is None:
                continue
            acceptable_settings = universe
            for j in members(x | z):
                digit = 1 if x & z & (1 << j) else 0 if x & (1 << j) else 2
                acceptable_settings &= planes[j][digit]
            acceptable[idx] |= acceptable_settings
    byte_count = (nsettings + 7) // 8
    width = (len(keys)+7)//8
    all_coverage = np.zeros((nsettings,width),dtype=np.uint8)
    for j, valid in enumerate(acceptable):
        binary = np.unpackbits(np.frombuffer(valid.to_bytes(byte_count,'little'),dtype=np.uint8),bitorder='little',count=nsettings)
        all_coverage[:,j//8] |= binary << (j%8)
    numbers = [setting_id(s) for s in packet['maximal_settings']]
    cov = [int.from_bytes(all_coverage[i].tobytes(),'little') for i in numbers]
    max_set = set(cov)
    require(len(max_set) == len(cov) == 10700, 'Invalid maximal table')
    covering = [sum(1 << j for j, c in enumerate(cov) if (c >> i) & 1) for i in range(len(keys))]
    # For every DISTINCT observed coverage pattern, exhaustively check that a listed
    # setting contains it. The 10,700 supplied choices are all actual settings.
    distinct = np.unique(all_coverage.view(np.dtype((np.void,width))).reshape(-1))
    allcols = (1 << len(cov)) - 1
    nonempty = 0
    for packed in distinct:
        m = int.from_bytes(packed.tobytes(),'little')
        nonempty += bool(m)
        candidate = allcols
        for i in members(m):
            candidate &= covering[i]
        require(candidate, 'A feasible setting is absent from the maximal-table reduction')
        if m in max_set:
            require(candidate.bit_count() == 1, 'Dominated column listed as maximal')
    supplied = packet['upper_settings']
    require(len(supplied) == len(set(supplied)) == 21, 'Invalid 21-setting cover')
    union = reduce(or_, (int.from_bytes(all_coverage[setting_id(s)].tobytes(),'little') for s in supplied), 0)
    require(union == (1 << len(keys))-1, '21-setting witness misses a required term')
    return cov, covering, nonempty


def prove(cov, covering, tree):
    nrows = len(covering)
    counts = defaultdict(int)
    def check(R, C, q, node):
        require(R != 0 and q >= 0, 'An infeasibility branch is already covered')
        counts['nodes'] += 1
        if q == 0:
            require(node == {'zero':1}, 'Invalid exhausted-budget leaf')
            return
        # Independently recompute strict inclusion after restriction to unfilled
        # terms. Equal residual columns use the smallest original index.
        unique = {}
        for j in members(C):
            m = cov[j] & R
            if m:
                unique.setdefault(m,j)
        distinct_cols = sum(1 << j for j in unique.values())
        C = 0
        for m,j in unique.items():
            sup = distinct_cols
            for i in members(m):
                sup &= covering[i]
            if sup == 1 << j:
                C |= sup
        def score(w):
            require(len({i for i,v in w}) == len(w) and all(type(v) is int and v > 0 and 0 <= i < nrows and (R >> i) & 1 for i,v in w), 'Invalid dual weight')
            loads = {j:sum(v for i,v in w if (cov[j] >> i) & 1) for j in members(C)}
            return sum(v for i,v in w), max(loads.values(),default=0), loads
        for w in node.get('reductions',[]):
            total, cap, loads = score(w)
            C = sum(1 << j for j,load in loads.items() if total-load <= (q-1)*cap)
            counts['reductions'] += 1
        if 'empty' in node:
            i = node['empty']
            require(0 <= i < nrows and (R >> i)&1 and not covering[i]&C, 'Invalid empty-class leaf')
            counts['empty_leaves'] += 1
        elif 'dual' in node:
            total, cap, _ = score(node['dual'])
            require(total > q*cap, 'Dual leaf does not exclude the budget')
            counts['dual_leaves'] += 1
        else:
            i = node['row']
            require(0 <= i < nrows and (R >> i)&1, 'Branch on inactive class')
            options = [j for j,_ in node['cases']]
            require(len(options) == len(set(options)) and set(options) == set(members(C & covering[i])), 'Branch list incomplete')
            counts['branches'] += 1
            for j,child in node['cases']:
                C ^= 1 << j
                check(R & ~cov[j], C, q-1, child)
    check((1<<nrows)-1,(1<<len(cov))-1,20,tree)
    return dict(counts)




def main():
    certificate = json.loads(gzip.decompress((HERE / 'certificate.json.gz').read_bytes()))
    base = HERE.parent.parent
    words = (base / 'pennylane' / 'inputs' / 'LiH.txt').read_text().splitlines()
    digest = hashlib.sha256(('\n'.join(words) + '\n').encode('ascii')).hexdigest()
    require(digest == '59f771981c386c2307d0c10168cc4d3dd189d0c6184696f9f9814d7fa3710275', 'Wrong PennyLane support')
    normalized = sorted(w for w in words if set(w) != {'I'})
    h = hashlib.sha256(('\n'.join(normalized) + '\n').encode('ascii')).hexdigest()
    manifest = json.loads((base / 'pennylane' / 'geometry' / 'manifest.json').read_bytes())
    records = [r for r in manifest['records'] if r['molecule'] == 'LiH']
    require(len({r['dataset_id'] for r in records}) == len(records) == 42, 'Expected 42 distinct LiH datasets')
    require(all(r['support_sha256'] == h and r['nonidentity_terms'] == 630 and r['qubits'] == 12
                for r in records), 'Geometry support differs')
    cov, covering, distinct = incidence(words, certificate)
    stats = prove(cov, covering, certificate['tree'])
    print(f"Native optimum 21, {len(records)} geometries, {len(covering)} classes, "
          f"{len(cov)} maximal settings, {distinct} distinct nonempty coverage patterns, {dict(stats)}")
    from actions import verify_actions
    verify_actions(words, certificate['upper_settings'])


if __name__ == '__main__':
    main()
