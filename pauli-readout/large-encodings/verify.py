"""Verify explicit clique and cover certificates directly on the original Pauli files."""
import argparse
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

HERE = Path(__file__).resolve().parent


def require(test, message):
    if not test:
        raise ValueError(message)


def read_source(source, row):
    member = Path('TaperingPaperHamiltonians') / row['molecule'] / row['source_file']
    if source.is_dir():
        candidate = source / member
        if not candidate.is_file():
            candidate = source / row['molecule'] / row['source_file']
        raw = candidate.read_bytes()
    else:
        for name,args in [('bsdtar',['-xOf']),('tar',['-xOf']),('7z',['x','-so'])]:
            exe = shutil.which(name)
            if exe:
                r = subprocess.run([exe,*args,str(source),member.as_posix()], capture_output=True)
                if r.returncode == 0 and r.stdout:
                    raw = r.stdout
                    break
        else:
            raise ValueError('Extract the RAR first or supply bsdtar or 7z')
    require(hashlib.sha256(raw).hexdigest() == row['source_sha256'], 'Source SHA-256 mismatch')
    data = raw.decode('ascii').splitlines()
    terms = [w for w,c in zip(data[::2],data[1::2]) if Decimal(c) and set(w) != {'I'}]
    require(len(terms) == len(set(terms)) == row['nonidentity'], 'Source term count mismatch')
    require(all(len(w) == row['qubits'] and set(w) <= set('IXYZ') for w in terms), 'Invalid Pauli string')
    return terms


def masks(w):
    return tuple(sum(1 << j for j,c in enumerate(w) if c in chars) for chars in ('XY','ZY'))


def verify(terms, cert, n):
    bases = cert['settings']
    require(all(len(s) == n and set(s) <= set('XYZ') for s in bases), 'Incomplete measurement setting')
    by_axis = [{c:sum(1 << j for j,b in enumerate(bases) if b[k] == c) for c in 'XYZ'} for k in range(n)]
    all_settings = (1 << len(bases)) - 1
    for w in terms:
        possible = all_settings
        for j,c in enumerate(w):
            if c != 'I':
                possible &= by_axis[j][c]
        require(possible, 'An input term has no covering setting')
    require(len(bases) == len(set(bases)), 'Repeated measurement setting')
    pack = cert['incompatible_terms']
    require(len(pack) == len(set(pack)) and set(pack) <= set(terms), 'Invalid clique member')
    vertices = [masks(w) for w in pack]
    for i,(x,z) in enumerate(vertices):
        require(all((x & b) != (z & a) for a,b in vertices[:i]), 'Compatible pair in proposed clique')
    return len(pack), len(bases)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('source',type=Path,help='Original RAR or extracted source directory')
    ap.add_argument('--negative-test',action='store_true')
    args = ap.parse_args()
    manifest = json.loads((HERE/'instances.json').read_text())
    if args.source.is_file():
        require(hashlib.sha256(args.source.read_bytes()).hexdigest() == manifest['archive_sha256'], 'Unexpected archive')
    for row in manifest['instances']:
        terms = read_source(args.source, row)
        cert = json.loads((HERE/row['certificate']).read_text())
        low,high = verify(terms,cert,row['qubits'])
        require((low,high) == (row['lower'],row['upper']), 'Incorrect bounds in manifest')
        if args.negative_test:
            sample = next(w for w in terms if 'X' in w)
            pos = sample.index('X')
            # Forcing Y everywhere on this wire prevents the chosen X word being read.
            bad = {**cert,'settings':[s[:pos]+'Y'+s[pos+1:] for s in cert['settings']]}
            try:
                verify(terms,bad,row['qubits'])
            except ValueError as e:
                require(str(e) == 'An input term has no covering setting', 'Wrong negative-test failure')
            else:
                raise ValueError('Broken cover escaped verification')
        print(f"{row['name']}: {len(terms)} nonidentity terms, certified bounds [{low}, {high}]")
    if args.negative_test:
        print('Four damaged covers rejected.')


if __name__ == '__main__':
    main()
