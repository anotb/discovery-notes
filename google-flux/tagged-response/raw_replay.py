"""Reconstruct archived integer counts without executing any pickle instructions."""
import argparse
import hashlib
import json
from pathlib import Path
import pickletools
import struct
import zlib
from urllib.request import Request, urlopen

import numpy as np

HERE = Path(__file__).resolve().parent
LINKS = list(range(1, 35, 2))
TABLE = np.unpackbits(np.arange(256, dtype=np.uint8)[:, None], axis=1, bitorder="little").astype(np.int64)
PART = np.arange(65536, dtype=np.uint32)
PACK = sum(((PART >> (2*bit + 1)) & 1) << bit for bit in range(8))


def literal_shots(path):
    """Locate protocol-5 literal buffers and the in-file list of readout bit labels."""
    words, markers = [], []
    with path.open("rb") as stream:
        while byte := stream.read(1):
            op = pickletools.code2op[byte.decode("latin1")]
            if op.name == "BYTEARRAY8":
                length, = struct.unpack("<Q", stream.read(8))
                if length >= 12000*8:
                    words.append((stream.tell(), length))
                stream.seek(length, 1)
            elif op.arg is not None:
                arg = op.arg.reader(stream)
                if op.name in ("SHORT_BINUNICODE", "BININT1"):
                    markers.append(arg)
    assert len(words) == 10 and words[0][1] == 12000*8
    i = markers.index("a")
    slots = [j for j in range(36) if markers[i-j:i] == list(range(j)) and
             markers[i+1:i+36-j] == list(range(j, 35))]
    assert len(slots) == 1
    return [np.memmap(path, dtype="<i8", offset=off, shape=size//8, mode="r") for off, size in words], slots[0]


def route_events(probe):
    """Enumerate every connected subset on the 3-by-4 vertex grid."""
    edges = sorted([(10*x+2*y+5, 3*x+y, 3*(x+1)+y) for x in range(3) for y in range(3)]
                   + [(10*x+2*y+1, 3*x+y, 3*x+y+1) for x in range(4) for y in range(2)])
    assert [q for q, _, _ in edges] == LINKS
    ids = np.arange(1 << 17, dtype=np.int32)
    adj = [((ids>>k)&1).astype(bool) for k in range(17)]
    reached = np.zeros((12, len(ids)), dtype=bool)
    reached[1] = True
    for _ in range(11):
        for k, (_, u, v) in enumerate(edges):
            joined = adj[k] & (reached[u] | reached[v])
            reached[u] |= joined
            reached[v] |= joined
    original = np.logical_and.reduce([adj[LINKS.index(q)] for q in (7, 13, 19, 23, 27)])
    assert np.all(reached[10][original])
    return reached[10].astype("uint8") + 2*original.astype("uint8") + 4*reached[10][ids & ~(1<<LINKS.index(probe))].astype("uint8")


def count_block(ids, tags, kinds):
    out = np.zeros((2, 21), dtype="int64")
    for start in (0, 8, 16):
        width = min(8, 17-start)
        index = (tags<<8) | ((ids>>start)&255)
        groups = np.bincount(index, minlength=512).reshape(2, 256)
        out[:, start:start+width] = groups @ TABLE[:, :width]
    groups = np.bincount((tags<<3)|kinds[ids], minlength=16).reshape(2, 8)
    out[:, 17] = groups.sum(1)
    out[:, 18:] = groups @ TABLE[:8, :3]
    return out


def rebuild(path, probe, slot, manifest):
    digest = hashlib.sha256()
    crc = 0
    with path.open("rb") as stream:
        while block := stream.read(4 << 20):
            digest.update(block)
            crc = zlib.crc32(block, crc)
    assert path.stat().st_size == manifest["bytes"]
    assert digest.hexdigest() == manifest["sha256"] and f"{crc:08x}" == manifest["crc32"]
    raw, declared = literal_shots(path)
    labels = list(range(35))
    labels.insert(slot, "a")
    mask = sum(1 << labels.index(v) for v in range(0,35,2))
    kinds = route_events(probe)
    counts = np.zeros((10, 30, 2, 2, 21), dtype="int64")
    for step, values in enumerate(raw):
        for b, shots in enumerate(np.split(values, 30)):
            for offset in range(0,len(shots),262144):
                w = shots[offset:offset+262144]
                assert w.min() >= 0 and w.max() < (1<<36)
                tags = (w>>slot)&1
                bare = (w & ((1<<slot)-1)) | ((w>>(slot+1))<<slot)
                ids = PACK[bare & 65535] | (PACK[(bare>>16)&65535]<<8) | (PACK[bare>>32]<<16)
                keep = (w&mask)==0
                counts[step,b,0] += count_block(ids, tags, kinds)
                counts[step,b,1] += count_block(ids[keep], tags[keep], kinds)
            assert counts[step,b,0,:,17].sum() == len(shots)
    return counts, declared


def download(path, record):
    """Read a single member; the SHA and ZIP CRC are checked by rebuild()."""
    start = record["offset"]
    stop = start + record["bytes_compressed"] + 1024
    request = Request(record["url"], headers={"Range":f"bytes={start}-{stop-1}", "Accept-Encoding":"identity"})
    temp = path.with_suffix(".partial")
    with urlopen(request,timeout=120) as res, temp.open("wb") as output:
        assert res.status == 206 and res.headers["Content-Range"].startswith(f"bytes {start}-{stop-1}/")
        header = res.read(30)
        assert header[:4] == b"PK\x03\x04" and struct.unpack_from("<H",header,8)[0] == 8
        n, x = struct.unpack_from("<HH",header,26)
        assert res.read(n).decode() == path.name
        res.read(x)
        dec = zlib.decompressobj(-15)
        remaining = record["bytes_compressed"]
        while remaining:
            chunk = res.read(min(2 << 20, remaining))
            assert chunk
            remaining -= len(chunk)
            output.write(dec.decompress(chunk))
            assert output.tell() <= record["bytes"]
        assert dec.eof and output.tell() == record["bytes"]
    temp.replace(path)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable verification.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("raw_dir", type=Path)
    p.add_argument("--member", help="One exact file name; default checks all.")
    p.add_argument("--download", action="store_true", help="Download missing selected members.")
    opts = p.parse_args()
    manifest = json.loads((HERE/"source.json").read_bytes())
    with np.load(HERE/"counts.npz", allow_pickle=False) as archive:
        counts = {key:archive[key] for key in archive.files}
    selected = [r for r in manifest["members"] if opts.member is None or r["name"] == opts.member]
    assert selected
    for r in selected:
        path = opts.raw_dir/r["name"]
        if opts.download and not path.exists():
            path.parent.mkdir(parents=True, exist_ok=True)
            download(path, r)
        hi = list(counts["fields"]).index(r["he"])
        qi = list(counts["probes"]).index(r["probe"])
        data, declared = rebuild(path, r["probe"], r["slot"], r)
        assert declared == r["declared"] and np.array_equal(data, counts["counts"][hi,qi])
        if r["slot"] != declared:
            uncorrected, _ = rebuild(path,r["probe"],declared,r)
            assert np.array_equal(uncorrected, counts["q23_declared"][hi])
        print("Verified", path.name, flush=True)


if __name__ == "__main__":
    main()
