"""Generate Gmsh 4.15.2 linear pyramid fixtures on two published CAD geometries."""

import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import gmsh
import numpy as np

HERE = Path(__file__).resolve().parent
UPSTREAM = HERE / "upstream"
SOURCES = {
    "t19": (
        "t19.geo",
        "931ae6dd195f76b03366e01bc800eecf9fa376252ce3b742ac3de7e54e9fb4c2",
    ),
    "coil": (
        "hybrid_mesh.geo",
        "b786dd0a58fdbea69580079cc1a67fd282a4b158c510053d55f2b9a3c6da30c7",
    ),
}


def generate(name, out):
    fn, digest = SOURCES[name]
    source = (UPSTREAM / fn).read_bytes()
    assert hashlib.sha256(source).hexdigest() == digest
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / fn
            if name == "coil":
                source = source.replace(
                    b"Layers{layersInd};", b"Layers{layersInd}; Recombine;"
                )
                source = source.replace(
                    b"Layers{layersMold};", b"Layers{layersMold}; Recombine;"
                )
            path.write_bytes(source)
            gmsh.open(str(path))
            gmsh.option.setNumber("General.NumThreads", 1)
            if name == "t19":
                gmsh.option.setNumber("Mesh.RecombineAll", 1)
            gmsh.logger.start()
            gmsh.model.mesh.generate(3)
            warnings = [
                s for s in gmsh.logger.get() if s.startswith(("Warning", "Error"))
            ]
            gmsh.logger.stop()
        ntags, coords, _ = gmsh.model.mesh.getNodes()
        xyz = coords.reshape(-1, 3)
        lookup = {int(t): i for i, t in enumerate(ntags)}

        def mesh_nodes(tags):
            return np.array([lookup[int(i)] for i in tags], dtype=np.int32)

        types, tags, connect = gmsh.model.mesh.getElements(3)
        cells = {int(t): (ts, c) for t, ts, c in zip(types, tags, connect)}
        ids, c = cells[7]
        data = dict(
            xyz=xyz, node_tags=ntags, nodes=mesh_nodes(c).reshape(-1, 5), ids=ids
        )
        quality = gmsh.model.mesh.getElementQualities(ids, "minDetJac")
        data["gmsh_bad_ids"] = ids[quality <= 0]
        count = {
            gmsh.model.mesh.getElementProperties(t)[0]: len(ts)
            for t, (ts, _) in cells.items()
        }
        if name == "t19":
            # The spline-swept pipe is Gmsh volume 13, with plane end caps 1001, 1003.
            assert sorted(
                s for _, s in gmsh.model.getBoundary([(3, 13)], oriented=False)
            ) == [1001, 1002, 1003]
            _, tets = gmsh.model.mesh.getElementsByType(4, 13)
            pyr_ids, _ = gmsh.model.mesh.getElementsByType(7, 13)
            data["pipe_tets"] = mesh_nodes(tets).reshape(-1, 4)
            data["pipe_pyr_ids"] = pyr_ids
            for key, tag in [("cold", 1001), ("hot", 1003)]:
                assert gmsh.model.getType(2, tag) == "Plane"
                cap, _, _ = gmsh.model.mesh.getNodes(2, tag, includeBoundary=True)
                data[key] = np.unique(mesh_nodes(cap))
        np.savez_compressed(out / (name + ".npz"), **data)
        print(
            json.dumps(
                dict(
                    mesh=name,
                    elements=count,
                    warnings=warnings,
                    gmsh_nonpositive_min_det_jac=data["gmsh_bad_ids"].tolist(),
                ),
                indent=2,
            )
        )
    finally:
        gmsh.finalize()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path, help="Directory for regenerated meshes")
    a = p.parse_args()
    if gmsh.__version__ != "4.15.2":
        raise ValueError("Use gmsh 4.15.2 to reproduce the frozen fixtures.")
    a.output.mkdir(exist_ok=True, parents=True)
    for name in SOURCES:
        generate(name, a.output)
