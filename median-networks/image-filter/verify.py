"""Check a 25-input median network against all 2^25 binary inputs (standard library)."""
import argparse
from functools import reduce
import json
from operator import or_
from pathlib import Path


def verify(path):
    circuit = json.loads(path.read_text())
    n = circuit['N']
    net = circuit['nw']
    if n != 25 or len(net) != circuit['L']:
        raise ValueError('Expected 25 inputs and the stated number of comparators')
    levels = [0] * n
    for a, b in net:
        if type(a) is not int or type(b) is not int or not 0 <= a < b < n:
            raise ValueError(f'Invalid ascending comparator {a}, {b}')
        levels[a] = levels[b] = max(levels[a], levels[b]) + 1
    if max(levels) != circuit['D']:
        raise ValueError('Incorrect stated depth')

    # A Python integer stores the truth values for one wire over a full block.
    low_bits = 18
    width = 1 << low_bits
    full = (1 << width) - 1
    low = []
    for i in range(low_bits):
        if i < 3:
            pattern = bytes([(0xAA, 0xCC, 0xF0)[i]])
        else:
            half = 1 << (i-3)
            pattern = bytes(half) + b'\xff' * half
        low.append(int.from_bytes(pattern * (width // (8 * len(pattern))), 'little'))

    # Histogram bit masks give the expected median independently of the network.
    counts = [1]
    for i in range(low_bits):
        step = 1 << i
        counts = [left | (right << step) for left, right in zip(counts + [0], [0] + counts)]
    expected = [reduce(or_, (value for k, value in enumerate(counts) if k+h >= 13), 0)
                for h in range(n - low_bits + 1)]
    mismatches = 0
    for high in range(1 << (n - low_bits)):
        values = low + [full if high >> j & 1 else 0 for j in range(n - low_bits)]
        for a, b in net:
            x, y = values[a], values[b]
            values[a], values[b] = x & y, x | y
        mismatches += (values[12] ^ expected[high.bit_count()]).bit_count()
    result = dict(inputs=n, comparators=len(net), depth=max(levels), tested=1 << n, mismatches=mismatches)
    print(json.dumps(result))
    return mismatches == 0


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('path', nargs='?', type=Path, default=Path(__file__).with_name('Median_25_88_13.json'))
    raise SystemExit(0 if verify(parser.parse_args().path) else 1)
