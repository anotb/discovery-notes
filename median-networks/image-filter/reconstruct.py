"""Recreate the 88-comparator circuit from the published 89-comparator parent."""
import argparse
import json
from pathlib import Path


def reconstruct(parent):
    if (parent['N'], parent['L'], parent['D']) != (25, 89, 13) or parent['nw'][71] != [13, 18]:
        raise ValueError('Expected the SorterHunter 25-input 89-comparator depth-13 parent')
    change = {13: 16, 16: 18, 18: 13}
    labels = list(range(25))
    depths = [0] * 25
    layers = {}
    for index, (a, b) in enumerate(parent['nw']):
        if index == 71:
            continue
        if index >= 77:
            a, b = change.get(a, a), change.get(b, b)
        low, high = labels[a], labels[b]
        if low > high:
            labels[a], labels[b] = high, low
            low, high = high, low
        depth = depths[low] = depths[high] = 1 + max(depths[low], depths[high])
        layers.setdefault(depth, []).append([low, high])
    return [gate for k in sorted(layers) for gate in sorted(layers[k])]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parent', type=Path)
    args = parser.parse_args()
    expected = json.loads(Path(__file__).with_name('Median_25_88_13.json').read_text())['nw']
    if reconstruct(json.loads(args.parent.read_text())) != expected:
        raise SystemExit('Reconstruction differs')
    print('All 88 comparators match.')
