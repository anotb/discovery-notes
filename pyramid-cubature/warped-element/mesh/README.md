# Four integration points on a swept pipe and a coil mold

One pyramid in a Gmsh CAD tutorial loses **26.48% of its local diffusion energy** under the ordinary 2 × 2 Gauss rule for the most affected nodal field. Across all 8,014 valid pyramids in that mesh, 1,336 have a field with an energy underestimate above 1%. A separate calculation on the complete pipe component puts the effect on its end-to-end conductance at just 0.081 parts per million for the same Gauss rule. Local worst cases and the solution selected by a boundary condition measure different things. [Worst-cell certificate](../real_cell.py) · [Complete pipe certificate](../pipe_certificate.py)

![Computed temperature on the swept solid pipe and a curve counting tutorial pyramids above each local quadrature-error threshold](pipe-and-census.png)

The left panel shows the complete pipe component. The right panel includes all four solids in the tutorial geometry. The conductance is an added unit-coefficient numerical test on the frozen discrete domain. No experimental measurements enter the comparison. [Figure code](plot.py)

## Geometry and validity

Gmsh tutorial 19 builds a smooth loft, a ruled loft, a filleted copy of the smooth loft, and a circular disk swept around a spline. We meshed the unchanged tutorial geometry with Gmsh 4.15.2, one thread, and the option `Mesh.RecombineAll=1`. This produced 51,476 tetrahedra and 8,017 linear five-node pyramids. A second geometry comes from Gmsh's OpenCASCADE hybrid coil–mold example. We enabled layer recombination in its wire and mold extrusions and otherwise kept its default dimensions. That mesh contains 12,877 tetrahedra, 9,580 prisms and 940 pyramids. These fixtures record our meshing choices on the authors' CAD inputs. [Tutorial 19](https://gmsh.info/doc/texinfo/gmsh.html#t19) · [Coil and mold CAD source](https://gitlab.onelab.info/gmsh/gmsh/-/blob/6f4263e60db2976a31cc163e84a8301f37def7fb/benchmarks/occ/hybrid_mesh.geo) · [Gmsh, Geuzaine and Remacle](https://doi.org/10.1002/nme.2579)

| Mesh | Five-node pyramids | Nonparallelogram bases | Nonplanar bases | Positive Jacobian throughout the open cell |
| --- | ---: | ---: | ---: | ---: |
| Tutorial 19, four CAD solids | 8,017 | 8,017 | 7,239 | 8,014 |
| Coil and mold | 940 | 60 | 0 | 940 |

The base-shape counts use a relative tolerance of $10^{-9}$. For cyclic base points $a,b,c,d$, we divide both the length of $a-b+c-d$ and its absolute projection onto the unit normal of $(b-a,d-a)$ by $|b-a|$. The sign check uses exact integers after clearing the common dyadic denominator of the stored coordinates. Elements **16261, 16352 and 48587** have both Jacobian signs at their base corners. Gmsh's own `minDetJac` check independently marked exactly these three cells. They are omitted from the energy statistics. All pyramids in the pipe component pass the sign test. [Geometry census](census.py) · [Mesh generator](regenerate.py)

## Worst errors by element

The nodal scalar field is unrestricted on each valid pyramid. Its energy is $u^T K u$ with constant unit conductivity. The table uses the largest relative underestimate over fields with positive energy. Subtracting an appropriate physical affine function makes the mean gradient vanish and attains the rank-one error bound in the parent derivation. For comparison the Euclidean nodal vector perpendicular to all affine nodal data gives 17.9155% at worst on tutorial 19, and 0.09593% on the coil–mold geometry.

| Mesh | Median | 90th percentile | 99th percentile | Maximum | Gmsh tag at maximum |
| --- | ---: | ---: | ---: | ---: | ---: |
| Tutorial 19 | 0.18192% | 1.27541% | 2.56618% | 26.47762% | 16221 |
| Coil and mold | <0.00001% | <0.00001% | 0.07525% | 0.09631% | 26414 |

The local numerical references use 48 × 48 Gauss points on the collapsed base. At that order the largest relative difference from the Lobatto result across the 8,014 valid tutorial pyramids was below $5.4\times10^{-13}$. The separate interval calculation for tutorial element 16221 encloses its worst possible underestimate between 26.4776135% and 26.4776255%. [All tutorial statistics](t19.census.json) · [Selected tutorial cells and original tags](t19.worst.json) · [Coil–mold statistics](coil.census.json) · [Selected coil–mold cells](coil.worst.json)

## End-to-end diffusion on the complete pipe

Tutorial volume 13 has 5,101 nodes, 16,191 tetrahedra and 2,532 pyramids. We set the temperature to zero on the 65 nodes of planar surface 1001 and to one on the 65 nodes of planar surface 1003. The lateral boundary is insulated, with no volumetric sources. Tetrahedra use their exact linear-element stiffness. Since the imposed temperature difference is one, the minimum of $u^T K u$ is both the total heat rate and the discrete conductance in model units.

| Points per base direction | Gauss conductance | Lobatto conductance |
| ---: | ---: | ---: |
| 2 | 0.02051574373235 | 0.02051709883269 |
| 3 | 0.02051574536032 | 0.02051574805922 |
| 4 | 0.02051574538480 | 0.02051574542149 |
| 12 | 0.02051574538557 | 0.02051574538557 |

These are floating-point solves. A direct check inverts the physical $3\times3$ Jacobian at each quadrature point for every pipe pyramid. The largest relative Frobenius difference from the rank-one assembly at orders 2 and 8 was $2.8\times10^{-15}$ or less. We also checked both terminal heat fluxes and the sum of the individual element energies. The separate interval replay includes roundoff and the free-node solve residual. It encloses the exact finite-element conductance between **0.02051574538479399 and 0.02051574542149569** using order four. The geometric discretization and the continuum PDE have their own errors. [Assembly and solve](pipe.py) · [Numerical checks](pipe-result.json) · [Roundoff and residual certificate](../pipe_certificate.py)

## Replay and source data

Both compressed fixtures contain binary64 positions, zero-based indices into those positions, and the original Gmsh element and node tags. The tutorial fixture includes the tetrahedra, pyramid tags and end-cap nodes for volume 13. Only the pyramids are retained for the coil–mold fixture. SHA-256 digests are in the [source manifest](sources.json).

```sh
python -m pip install numpy scipy
python census.py
python pipe.py
```

To regenerate both fixtures into a separate directory, install `gmsh==4.15.2` and run `python regenerate.py regenerated`. The frozen calculation used the Windows wheel. A second generation on that host reproduced both archives byte for byte. Builds on other platforms can order or place mesh nodes differently. Use the frozen inputs to test the numbered cells. Install Matplotlib and run `python plot.py` to redraw the figure.

The two files under [upstream](upstream/) are unmodified Gmsh source files at revision `6f4263e60db2976a31cc163e84a8301f37def7fb`. They retain Gmsh's GPL version 2 or later with its stated exception. The same terms accompany the two generated mesh fixtures. The generator shows every meshing change and includes the original file digests. [Gmsh license](upstream/LICENSE.txt) · [Pinned tutorial source](https://gitlab.onelab.info/gmsh/gmsh/-/blob/6f4263e60db2976a31cc163e84a8301f37def7fb/tutorials/t19.geo)

Rahil Banthia
