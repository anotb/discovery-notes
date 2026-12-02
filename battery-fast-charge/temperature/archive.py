"""Read only the requested HDF5 blocks from the authors' public MATLAB archive."""

import io
from pathlib import Path

import h5py
import requests

ASSET = "https://data.matr.io/assetstore/85/13/851331bb015245eba64586099449fa93"
LENGTH = 2601295745
BLOCK = 131072


class RangedFile(io.RawIOBase):
    def __init__(self, folder):
        self.pos = 0
        self.folder = Path(folder)
        self.folder.mkdir(exist_ok=True, parents=True)
        self.session = requests.Session()

    def seekable(self):
        return True

    def readable(self):
        return True

    def seek(self, offset, whence=0):
        self.pos = (0, self.pos, LENGTH)[whence] + offset
        if self.pos < 0:
            raise ValueError("Negative file offset")
        return self.pos

    def tell(self):
        return self.pos

    def block(self, n):
        start = n * BLOCK
        end = min(LENGTH, start + BLOCK) - 1
        cached = self.folder / str(n)
        if cached.exists() and cached.stat().st_size == end - start + 1:
            return cached.read_bytes()
        with self.session.get(
            ASSET, headers={"Range": f"bytes={start}-{end}"}, stream=True, timeout=30
        ) as r:
            r.raise_for_status()
            expected = f"bytes {start}-{end}/{LENGTH}"
            if r.status_code != 206 or r.headers.get("Content-Range") != expected:
                raise IOError(f"Archive did not serve the requested range {expected}")
            data = r.raw.read(end - start + 2)
        if len(data) != end - start + 1:
            raise IOError("Incomplete HDF5 range")
        cached.write_bytes(data)
        return data

    def read(self, n=-1):
        if n < 0:
            n = LENGTH - self.pos
        end = min(self.pos + n, LENGTH)
        parts = []
        while self.pos < end:
            block, offset = divmod(self.pos, BLOCK)
            values = self.block(block)
            take = min(end - self.pos, len(values) - offset)
            parts.append(values[offset : offset + take])
            self.pos += take
        return b"".join(parts)

    def readinto(self, buffer):
        result = self.read(len(buffer))
        buffer[: len(result)] = result
        return len(result)

    def close(self):
        self.session.close()
        super().close()


def records(folder):
    with RangedFile(folder) as f, h5py.File(f, "r") as h:
        batch = h["batch"]
        assert batch["cycles"].shape == (45, 1)
        for cell in range(45):
            policy = "".join(
                map(chr, h[batch["policy_readable"][cell, 0]][()].ravel().astype(int))
            )
            cycles = h[batch["cycles"][cell, 0]]
            for k in (1, 10):
                yield (
                    cell,
                    k,
                    policy,
                    {
                        z: h[cycles[z][k - 1, 0]][()].ravel()
                        for z in ("I", "t", "T", "Qc")
                    },
                )
