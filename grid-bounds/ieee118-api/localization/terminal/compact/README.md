# Offline proof inputs

The [independent verifier](../independent/) reconstructs each regional voltage matrix from the network and the dual multipliers, then checks the matrix with directed interval arithmetic. It can therefore dispense with the approximate Cholesky factors stored in the full rational witnesses. The compressed input for **all 292 regions** is **2,273,144 bytes**, compared with **28,890,160 bytes** for the complete witness archive. Both replays cover exactly the same tree.

The compact file is included in Git. To reproduce it from the release archive, run this from this directory:

```sh
python make.py /path/to/ieee118-api-terminal-witnesses.zip --output rebuilt.json.gz
```

The conversion checks the full archive hash, all 292 original witness hashes and the set of file names. It removes only the `cholesky_lower` member from each witness, serializes all remaining fields in a canonical order and compresses the result. The canonical JSON SHA-256 is `f33333558ff4d3e30663b8590c6d063ecdfd8c4ab83bfd971eb0179284c3f30c`. The bundled gzip SHA-256 is `f08ac260a0f71f0b30bf643038cbb2c6308cb5b1205b1f0d912ec93f85641f63`. [Full witness provenance](../asset.json)
