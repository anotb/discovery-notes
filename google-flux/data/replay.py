"""Check the released histograms or rebuild them from the two pinned hardware files."""
import argparse
import hashlib
import json
from pathlib import Path
import pickletools
import shutil
import struct
import tempfile
from urllib.request import Request, urlopen
import zlib

import numpy as np

HERE = Path(__file__).resolve().parent
MANIFEST = json.loads((HERE / 'manifest.json').read_bytes())
ANCILLA_MASK = sum(1 << i for i in range(0, 35, 2))
NWORDS = 1 << 17


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_json(path):
    return json.loads(path.read_bytes())


def load_npz(path):
    with np.load(path, allow_pickle=False) as archive:
        return {name: archive[name] for name in archive.files}


def verify_raw(path, source):
    sha = hashlib.sha256()
    crc = 0
    with path.open('rb') as f:
        while block := f.read(4 << 20):
            sha.update(block)
            crc = zlib.crc32(block, crc)
    require(path.stat().st_size == source['size'], f'Incorrect byte size: {path.name}')
    require(f'{crc:08x}' == source['zip_crc32'], f'CRC32 mismatch: {path.name}')
    require(sha.hexdigest() == source['sha256'], f'SHA-256 mismatch: {path.name}')


def download_member(path, source):
    start, stop = source['member_header_offset'], source['next_header_offset']
    request = Request(MANIFEST['archive_url'], headers={
        'Range': f'bytes={start}-{stop-1}', 'Accept-Encoding': 'identity',
    })
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp, urlopen(request, timeout=120) as response:
        expected_range = f"bytes {start}-{stop-1}/{MANIFEST['archive_size']}"
        require(response.status == 206 and response.headers.get('Content-Range') == expected_range,
                'Zenodo did not return the requested byte range')
        header = response.read(30)
        require(header[:4] == b'PK\x03\x04' and struct.unpack_from('<H', header, 8)[0] == 8,
                'Expected a ZIP member with DEFLATE compression')
        name_length, extra_length = struct.unpack_from('<HH', header, 26)
        require(response.read(name_length).decode() == path.name, 'ZIP member name mismatch')
        response.read(extra_length)
        compressed_left = source['zip_compressed_size']
        decompressor = zlib.decompressobj(-15)
        output = Path(tmp) / path.name
        with output.open('wb') as out:
            while compressed_left:
                block = response.read(min(2 << 20, compressed_left))
                require(block, 'Compressed member ended early')
                compressed_left -= len(block)
                out.write(decompressor.decompress(block))
                require(out.tell() <= source['size'], 'Member exceeds its expected size')
            out.write(decompressor.flush())
        require(decompressor.eof and not decompressor.unused_data, 'Invalid DEFLATE termination')
        verify_raw(output, source)
        shutil.move(output, path)


def numeric_buffers(path):
    """Locate protocol-5 literal byte arrays without executing any pickle instructions."""
    buffers = []
    strings = []
    with path.open('rb') as f:
        while byte := f.read(1):
            op = pickletools.code2op[byte.decode('latin-1')]
            if op.name == 'STOP':
                break
            if op.name == 'BYTEARRAY8':
                size, = struct.unpack('<Q', f.read(8))
                buffers.append((f.tell(), size))
                f.seek(size, 1)
            elif op.arg is not None:
                value = op.arg.reader(f)
                if op.name == 'SHORT_BINUNICODE':
                    strings.append(value)
    require(len(buffers) == 34, 'Unexpected buffer count')
    require([size for _, size in buffers[:3]] == [1200, 240, 280],
            'Unexpected parameter, step or qubit-order array')
    require(buffers[-1][1] == 24, 'Unexpected trailing metadata buffer')
    return buffers, strings


def map_array(path, buffer, dtype):
    offset, size = buffer
    itemsize = np.dtype(dtype).itemsize
    require(size % itemsize == 0, 'Unaligned array size')
    return np.memmap(path, mode='r', offset=offset, dtype=dtype, shape=size // itemsize)


def rebuild(path, metadata):
    # The raw hash has already been verified. These two pinned frames share this layout.
    buffers, strings = numeric_buffers(path)
    columns = ['Je', 'Jm', 'he', 'lambda', 'dt']
    field_values = map_array(path, buffers[0], '<f8').reshape(len(columns), 30)
    steps = map_array(path, buffers[1], '<i8')
    order = map_array(path, buffers[2], '<i8')
    require(np.array_equal(order, np.arange(35)), 'Unexpected physical bit sequence')
    state = 'wala+no_string' if 'no_initial_string' in path.name else 'wala+string'
    require(strings.count(state) == 30, 'Unexpected state-preparation labels')
    raw = np.zeros((30, NWORDS), dtype=np.uint32)
    kept = np.zeros_like(raw)
    before = np.empty((30, 30), dtype=np.int64)
    after = np.empty_like(before)
    offsets, indices, counts = [0], [], []
    packed = np.zeros(65536, dtype=np.uint32)
    block_bits = np.arange(65536, dtype=np.uint32)
    for j in range(8):
        packed |= ((block_bits >> (2*j + 1)) & 1) << j
    for r, buf in enumerate(buffers[3:-1]):
        words = map_array(path, buf, '<i8')
        row = metadata['conditions'][r]
        require(all(field_values[j, r] == row[key] for j, key in enumerate(columns)),
                f'Condition {r} parameters differ')
        require(row['row'] == row['dataframe_index'] == r and row['initial_state'] == state and
                row['step'] == steps[r] and words[:3].tolist() == row['first_words'] and
                len(words) == row['shots_before'], f'Condition {r} metadata differs')
        for b, batch in enumerate(np.split(words, 30)):
            block_counts = np.zeros(NWORDS, dtype=np.uint32)
            for start in range(0, len(batch), 524288):
                w = batch[start:start+524288]
                require(w.min() >= 0 and w.max() < (1 << 35), 'Invalid physical word')
                link_words = packed[w & 65535] | (packed[(w >> 16) & 65535] << 8) | (packed[w >> 32] << 16)
                raw[r] += np.bincount(link_words, minlength=NWORDS).astype(np.uint32)
                valid = (w & ANCILLA_MASK) == 0
                block_counts += np.bincount(link_words[valid], minlength=NWORDS).astype(np.uint32)
            before[r, b], after[r, b] = len(batch), block_counts.sum()
            kept[r] += block_counts
            nonzero = np.flatnonzero(block_counts).astype(np.uint32)
            indices.append(nonzero)
            counts.append(block_counts[nonzero])
            offsets.append(offsets[-1]+len(nonzero))
        require(kept[r].sum() == row['shots_after'], f'Condition {r} retained-shot count differs')
    return {'unfiltered':raw, 'ancillas_zero':kept}, {
        'indptr':np.array(offsets, dtype=np.int64), 'indices':np.concatenate(indices),
        'counts':np.concatenate(counts), 'shots_before':before, 'shots_after':after,
    }


def check_compact(meta, pooled, batches):
    raw, kept = pooled['unfiltered'], pooled['ancillas_zero']
    require(raw.shape == kept.shape == (30, NWORDS) and np.all(kept <= raw), 'Invalid pooled arrays')
    require(np.array_equal(raw.sum(axis=1), batches['shots_before'].sum(axis=1)), 'Raw totals differ')
    for r, row in enumerate(meta['conditions']):
        total = np.zeros(NWORDS, dtype=np.uint64)
        for b in range(30):
            p = 30*r + b
            lo, hi = batches['indptr'][p:p+2]
            ids, freq = batches['indices'][lo:hi], batches['counts'][lo:hi]
            require(np.all(ids[1:] > ids[:-1]) and freq.sum() == batches['shots_after'][r,b],
                    f'Invalid sparse block ({r}, {b})')
            total[ids] += freq
        require(np.array_equal(total, kept[r]) and total.sum() == row['shots_after'] and
                raw[r].sum() == row['shots_before'], f'Condition {r} failed to reconcile')
    return int(raw.sum()), int(kept.sum())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--raw-dir', type=Path, help='Verify and replay the original files; download missing members here')
    parser.add_argument('--write-to', type=Path, help='Write the rebuilt NumPy arrays to this directory')
    args = parser.parse_args()
    if args.write_to and not args.raw_dir:
        parser.error('--write-to needs --raw-dir')
    if args.write_to and args.write_to.resolve() == HERE:
        parser.error('Choose a different directory for rebuilt files')
    for filename, expected in MANIFEST['derived_sha256'].items():
        with (HERE / filename).open('rb') as f:
            require(hashlib.file_digest(f,'sha256').hexdigest() == expected, f'SHA-256 mismatch: {filename}')
    for member, source in MANIFEST['raw_members'].items():
        stem = Path(member).stem
        meta = read_json(HERE / (stem+'.hist.json'))
        pooled = load_npz(HERE / (stem+'.hist.npz'))
        batches = load_npz(HERE / (stem+'.batches.npz'))
        total, kept = check_compact(meta, pooled, batches)
        print(f'{stem}: {total:,} raw, {kept:,} retained, 900 blocks reconciled')
        if args.raw_dir is None:
            continue
        args.raw_dir.mkdir(parents=True, exist_ok=True)
        path = args.raw_dir / member
        if path.exists():
            verify_raw(path, source)
        else:
            download_member(path, source)
        new_pooled, new_batches = rebuild(path, meta)
        for suffix, actual, expected in [('hist',new_pooled,pooled), ('batches',new_batches,batches)]:
            require(actual.keys() == expected.keys() and all(
                a.dtype == expected[k].dtype and np.array_equal(a,expected[k]) for k,a in actual.items()),
                f'{member} produced different {suffix} arrays')
            if args.write_to:
                args.write_to.mkdir(parents=True, exist_ok=True)
                np.savez_compressed(args.write_to / f'{stem}.{suffix}.npz', **actual)
        print(f'{member}: source CRC32 and SHA-256 verified; all raw-derived counts agree')


if __name__ == '__main__':
    main()
