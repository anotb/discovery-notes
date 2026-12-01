"""Check six optimal local-readout certificates against the published molecular Hamiltonians."""
import argparse
from decimal import Decimal
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import shutil
import subprocess


HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def table(source, molecule, name, digest):
    if source.is_dir():
        candidates = [source / molecule / name, source / 'TaperingPaperHamiltonians' / molecule / name]
        raw = next(p for p in candidates if p.is_file()).read_bytes()
    else:
        member = f'TaperingPaperHamiltonians/{molecule}/{name}'
        for exe, args in [('bsdtar', ['-xOf']), ('tar', ['-xOf']), ('7z', ['x', '-so'])]:
            tool = shutil.which(exe)
            if not tool:
                continue
            result = subprocess.run([tool, *args, str(source), member], capture_output=True)
            if result.returncode == 0 and result.stdout:
                raw = result.stdout
                break
        else:
            raise ValueError('Extract the RAR and pass its directory, or install bsdtar or 7z')
    require(hashlib.sha256(raw).hexdigest() == digest, f'Unexpected SHA-256 for {name}')
    lines = raw.decode().splitlines()
    d = {w: Decimal(v) for w, v in zip(lines[::2], lines[1::2])}
    require(len(d)*2 == len(lines) and all(d.values()), f'Duplicate or zero term in {name}')
    return d


def bits(w):
    return tuple(sum(1 << i for i, ch in enumerate(w) if ch in group) for group in ('XY', 'ZY'))


def encoded(w, kind):
    x, z = bits(w)
    sign = 1
    n = len(w)
    for c in range(n-1):
        t = c+1 if kind == 'parity' else c | (c+1)
        if t >= n:
            continue
        xc, xt, zc, zt = (x >> c) & 1, (x >> t) & 1, (z >> c) & 1, (z >> t) & 1
        if xc and zt and xt == zc:
            sign = -sign
        x ^= xc << t
        z ^= zt << c
    return ''.join('IXZY'[((x >> j) & 1) + 2*((z >> j) & 1)] for j in range(n)), sign


def prove(words, cert, n):
    settings, units, capacity = cert['settings'], cert['units'], cert['capacity']
    require(len(settings) == len(set(settings)) and all(len(s) == n and set(s) <= set('XYZ') for s in settings), 'Invalid or repeated basis')
    masks = [bits(w) for w in words]
    bases = [bits(w) for w in settings]
    for x,z in masks:
        require(any((x & b) == (z & a) for a,b in bases), 'A target Pauli term is uncovered')
    require(capacity in (1,2) and units.keys() <= set(words), 'Invalid dual support or capacity')
    items = [(bits(w), v) for w,v in units.items()]
    require(all(type(v) is int and 1 <= v <= capacity for (_, v) in items), 'Invalid weight')
    neighbors = [0]*len(items)
    for i, ((a,b),v) in enumerate(items):
        for j, ((x,z),w) in enumerate(items[:i]):
            if (a & z) == (b & x):
                require(v+w <= capacity, 'One compatible pair exceeds the dual capacity')
                require(neighbors[i] & neighbors[j] == 0, 'One compatible triple exceeds the dual capacity')
                neighbors[i] |= 1 << j
                neighbors[j] |= 1 << i
    dual = Fraction(sum(units.values()),capacity)
    lower = (dual.numerator + dual.denominator - 1)//dual.denominator
    require(lower == len(settings), 'Lower and upper bounds differ')
    return len(settings), str(dual)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('source', type=Path, help='Original RAR, its extraction root, or the TaperingPaperHamiltonians directory')
    ap.add_argument('--negative-test', action='store_true')
    args = ap.parse_args()
    manifest = json.loads((HERE/'instances.json').read_text())
    if args.source.is_file():
        require(hashlib.sha256(args.source.read_bytes()).hexdigest() == manifest['archive_sha256'], 'Unexpected archive SHA-256')
    for r in manifest['instances']:
        n, mol = r['qubits'], r['molecule']
        original = table(args.source, mol, r['source_file'], r['source_sha256'])
        jw = table(args.source, mol, mol+'JW.txt', r['jw_sha256'])
        rebuilt = {s: sign*coefficient for w,coefficient in jw.items() for s,sign in [encoded(w,r['encoding'])]}
        require(rebuilt.keys() == original.keys(), 'Pauli supports differ after re-encoding')
        error = max(abs(v-rebuilt[k]) for k,v in original.items())
        require(error < Decimal('1e-12'), 'Signed coefficients differ above tolerance')
        words = [w for w in original if w != 'I'*n]
        require(len(words) == r['nonidentity'], 'Unexpected nonidentity term count')
        cert = json.loads((HERE/r['certificate']).read_text())
        result, dual = prove(words,cert,n)
        require(result == r['optimum'], 'Unexpected optimum')
        if args.negative_test:
            corrupted = dict(cert,settings=cert['settings'][1:])
            try:
                prove(words,corrupted,n)
            except ValueError as e:
                require(str(e) == 'A target Pauli term is uncovered', f'Unexpected negative control result: {e}')
            else:
                raise ValueError('A removed essential setting escaped verification')
        print(f"{r['name']}: {len(words)} terms, {result} settings, dual {dual}, maximum coefficient difference {error}")
    if args.negative_test:
        print('All six negative controls rejected the missing setting.')


if __name__ == '__main__':
    main()
