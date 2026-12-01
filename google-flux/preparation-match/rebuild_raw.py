"""Rebuild the unheralded compilation histograms at lambda=0.5, step=9."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / 'data'
sys.path.insert(0, str(DATA))
import replay


def file_hash(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def extract(preparation, raw_dir, output_dir):
    stem = f'fig5bc_raw_bitstrings_{preparation}'
    filename = stem + '.pkl'
    path = raw_dir / filename
    source = replay.MANIFEST['raw_members'][filename]
    if path.is_file():
        replay.verify_raw(path, source)
    else:
        replay.download_member(path, source)
    buffers, labels = replay.numeric_buffers(path)
    parameters = replay.map_array(path, buffers[0], '<f8').reshape(5, 30)
    steps = replay.map_array(path, buffers[1], '<i8')
    row, = np.flatnonzero((parameters[3] == 0.5) & (steps == 9))
    state = 'wala+no_string' if preparation == 'no_initial_string' else 'wala+string'
    assert labels.count(state) == 30
    assert np.array_equal(replay.map_array(path, buffers[2], '<i8'), np.arange(35))
    assert np.array_equal(parameters[:, row], [1.0, 1.0, 1.4, 0.5, 0.3])
    raw_buffer = buffers[3+row]
    words = replay.map_array(path, raw_buffer, '<i8')
    nshots, remainder = divmod(len(words), 30)
    assert remainder == 0
    boundaries = np.arange(31, dtype=np.int64) * nshots
    counts = np.zeros((30, 1 << 17), dtype=np.uint32)
    for block, (start, stop) in enumerate(zip(boundaries[:-1], boundaries[1:])):
        shots = words[start:stop]
        packed = np.zeros(len(shots), dtype=np.uint32)
        for bit, physical_id in enumerate(range(1, 35, 2)):
            packed |= (((shots >> physical_id) & 1) << bit).astype(np.uint32)
        counts[block] = np.bincount(packed, minlength=1 << 17)
    assert np.all(counts.sum(axis=1) == nshots)
    pooled_path = DATA / (stem + '.hist.npz')
    assert file_hash(pooled_path) == replay.MANIFEST['derived_sha256'][pooled_path.name]
    with np.load(pooled_path, allow_pickle=False) as released:
        assert np.array_equal(counts.sum(axis=0), released['unfiltered'][row])
    out = output_dir / (preparation + '.npz')
    np.savez_compressed(out, counts=counts, row_boundaries=boundaries)
    with np.load(out, allow_pickle=False) as saved:
        assert np.array_equal(saved['counts'], counts)
        assert np.array_equal(saved['row_boundaries'], boundaries)
    return dict(source_file=filename, source_sha256=source['sha256'], source_crc32=source['zip_crc32'],
                source_row=int(row), source_row_first_byte=raw_buffer[0], source_row_bytes=raw_buffer[1],
                initial_state=state, Je=1, Jm=1, he=1.4, coupling_lambda=0.5, step=9, dt=0.3,
                shots_per_block=nshots, total_samples=len(words), block_boundaries=boundaries.tolist(),
                output=out.name, output_sha256=file_hash(out), reference_file=pooled_path.name,
                reference_sha256=replay.MANIFEST['derived_sha256'][pooled_path.name])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--raw-dir', type=Path, required=True,
                        help='Existing source files, or a directory for the two original Zenodo members')
    parser.add_argument('--output', type=Path, required=True, help='Directory for the rebuilt arrays and manifest')
    args = parser.parse_args()
    if args.output.resolve() == HERE:
        parser.error('Use a separate output directory for the rebuilt files')
    args.raw_dir.mkdir(parents=True, exist_ok=True)
    args.output.mkdir(parents=True, exist_ok=True)
    result = {
        'record':'https://doi.org/10.5281/zenodo.15008487',
        'encoding':'counts[b,w] is the number of shots in compile b with compact link word w. Bit j of w is physical qubit 2j+1. All shots are retained.',
        'boundaries':'Offsets in shots relative to the start of source_row, zero-based, half-open. Offsets in the original file are source_row_first_byte + 8*offset.',
        'sources':[extract(arm, args.raw_dir, args.output) for arm in ('initial_string','no_initial_string')]
    }
    (args.output / 'manifest.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    for arm in result['sources']:
        print(arm['output'], arm['shots_per_block'], arm['total_samples'], arm['output_sha256'])
