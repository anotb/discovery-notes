# When a shell of 32 charges buckles

Put a charge at each corner of a regular icosahedron. Put one above the center of each triangular face, at the same distance from the center of the sphere. These 32 charges make a familiar solution to the Thomson problem. Wales and Ulker list its ordinary Coulomb energy as 412.2612746. We kept their geometry and asked how short the reach of the repulsion could get before the charges would prefer to move. [Cambridge Cluster Database, entry 32](https://www-wales.ch.cam.ac.uk/~wales/CCD/Thomson/table.html)

**Five independent ways of deforming the shell become unstable at the same point.** We found one transition for screened Coulomb repulsion and one for power-law repulsion. In both cases the shell is a strict local minimum up to the transition, apart from rotations. Beyond it the energy decreases in five independent directions and increases in the other 56. This describes small motions around this configuration. Which arrangement has the lowest energy overall is a separate question.

| Pair energy at distance r on a unit sphere | Interval containing the transition |
| --- | --- |
| Screened Coulomb, exp(−κr)/r | 37.7112715 < κ < 37.7112716 |
| Power law, 1/rˢ | 24.8144297 < s < 24.8144298 |

At the transition itself all five curvatures vanish, but the fourth-order energy still holds the shell in place. Just beyond it, the lowest-energy nearby shapes come in a left- and right-handed pair. Two separate interval calculations establish the result for both interactions. [Mirror branches, figure and proof](critical/)

### Where the five come from

Fowler and colleagues studied the contact framework made by the 60 shortest links on this shell. They identified five independent motions that preserve those link lengths to first order. Our calculation includes all 496 pairs. At long range, the other pairs help stabilize the shell. As the interaction gets shorter, five curvatures reach zero together. The nearest-link motions also give an explicit space on which to prove instability for arbitrarily short-range interactions. [Fowler and colleagues, section 4](https://doi.org/10.1098/rspa.2008.0164)

### How the calculation works

The shell is stationary for either interaction at every parameter value. A rotation about any vertex or face center fixes that charge and rotates its tangent plane, so its tangential force must vanish. Removing the three whole-shell rotations leaves 61 coordinates.

For a pair with positions p and q, tangent velocities v and w, and separation r, write A = [(p−q)·(v−w)]², L = |v−w|² and W = |v|² + |w|². Its second variation along the sphere is aA − bL + br²W/2, with a = (U″−U′/r)/r² and b = −U′/r. The W term accounts for the curvature of the sphere. The code groups the pairs by separation and encloses each coefficient over a closed parameter interval. Since A, L and W are nonnegative forms, this gives upper and lower bounds on the full Hessian. Floating-point linear algebra suggests a change of basis. Interval arithmetic then verifies the signs by strict diagonal dominance in a dyadic basis.

Inside each narrow transition interval, the program separates a band of five eigenvalues using the Hessian at zero as a positive reference metric. For the power law we first divide out the exponent and use the logarithmic potential at zero. The five-dimensional band is invariant under the icosahedral rotation group. There is no invariant tangent field, since each site's stabilizer rotates its tangent plane. The group also has no nontrivial real representations of dimension one or two. A five-dimensional invariant space must therefore be irreducible here, so a symmetric invariant operator on it has just one eigenvalue. The verifier bounds the derivative after a positive exponential rescaling, proving that this eigenvalue crosses zero once.

Past the transition, a second interval calculation counts the signs up to parameter 300. From there on, the five exact nearest-link flexes and a complementary space of dimension 56 give bounds valid all the way to infinity. Together the two calculations cover every positive parameter and the ordinary Coulomb endpoint κ = 0.

### Reproduce it

Install NumPy and `python-flint==0.9.0`, then run these four commands in this directory with ordinary Python. The JSON files hold the interval partitions and flex vectors. Each command reconstructs the geometry and checks its part of the proof.

```sh
python certify.py yukawa --verify
python postcritical.py yukawa --verify
python certify.py riesz --verify
python postcritical.py riesz --verify
```
