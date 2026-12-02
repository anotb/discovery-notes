# The energy cost of switching between the mirror shells

Just beyond the buckling transition, a shell can switch handedness without returning to its undeformed shape. For screened Coulomb repulsion, the least energy barrier approaches **34.06%** of the energy it would take to restore the symmetric shell. For inverse-power repulsion the fraction approaches **31.83%**. These are limits as the interaction parameter approaches its critical value from the buckled side. They describe an energy barrier between two specific wells. A switching time would also depend on the dynamics. [The two shells and their local energy](../)

Let the well depth be the energy of the undeformed shell minus that of either mirror minimum. The switching barrier is the infimum, over continuous paths connecting the mirror shapes, of the maximum energy along a path minus the minimum's energy. Rigid rotations and permutations of the charges are free.

## Crossing between two groups of three axes

In the five-dimensional soft space the angular variable has six coordinates with $\sum_i x_i=0$ and $\sum_i x_i^2=1$. The angular energy is determined by $f(x)=\sum_i x_i^4$. Its 20 minima have three positive and three negative entries of equal size, so $f=1/6$. The proper rotations split these minima into two mirror-related families.

The smallest possible maximum of $f$ on a path between opposite families is exactly **1/4**. To get a path, exchange a positive and negative entry along

$$
x(t)=\frac{(1,1,-1,-1,t,-t)}{\sqrt{4+2t^2}},\qquad -1\le t\le1 .
$$

Here $f=(4+2t^4)/(4+2t^2)^2\le 1/4$. A sequence of these exchanges can connect any two choices of three positive entries.

For the lower bound, every stationary coordinate is a root of the same cubic $4x^3-2\lambda x-\mu=0$. If there are two distinct values, the smaller multiplicity is one, two or three, giving $f=7/10$, $1/4$ or $1/6$. If all three roots occur, their sum is zero. Multiplicities $(4,1,1)$ force the fourfold root to vanish and give $f=1/2$. Multiplicities $(3,2,1)$ force two roots to coincide. With $(2,2,2)$ the three roots $a,b,c$ have sum zero and $a^2+b^2+c^2=1/2$, giving $f=1/4$. There are no critical values strictly between $1/6$ and $1/4$. The minima are isolated. Sublevel components on this compact sphere cannot merge across an interval with no critical value: following the negative gradient, divided by its squared norm, retracts one regular level onto another. Identifying proper rotations still leaves the two handed families distinct.

## Restoring the radial coordinate

Let $\delta$ measure the distance past the transition. After scaling the soft amplitude by $\sqrt\delta$ and the energy difference by $\delta^2$, the reduced energy converges on bounded sets to

$$
-ar^2+r^4(\alpha+\beta f),\qquad a>0,\quad \beta>0 .
$$

At fixed angle this has minimum $-a^2/[4(\alpha+\beta f)]$. The angular exchange paths can follow that minimizing radius. Any path avoiding the origin must cross the angular barrier; one through the origin reaches the higher energy zero. The limiting barrier divided by the well depth is therefore

$$
1-\frac{\alpha+\beta/6}{\alpha+\beta/4}
=\frac{\beta}{12\alpha+3\beta}.
$$

Minimizing over the hard directions gives a lower bound for every path and an attainable choice for the upper path. Positivity of the reduced quartic bounds the scaled radii of all paths that could improve on the negative trial barrier level. Uniform convergence on this bounded region transfers the limiting minimax value to the full energy. At criticality the parent is a strict local minimum modulo rotations. The boundary of a sufficiently small fixed neighborhood therefore costs a positive energy, which persists near criticality. Paths leaving this neighborhood cannot undercut the connecting paths once $\delta$ is sufficiently small.

| Interaction | Enclosure of the limiting barrier / well-depth ratio |
| --- | ---: |
| Screened Coulomb | 0.340601 to 0.340603 |
| Inverse power | 0.318274 to 0.318286 |

The interval verifier narrows the critical root by proving the Hessian signs at both endpoints, eliminates the hard modes and evaluates the ratio. A separate implementation bounds the relaxed quartic in a threefold and a fivefold direction. Their angular values are $1/6$ and $7/10$, so the same ratio is $5(Q_5-Q_3)/(27Q_3+5Q_5)$. This gives independent enclosures of 0.34059 to 0.34061 and 0.31827 to 0.31831, respectively. [Independent directional calculation](../independent/) · [Tight ratio certificate](ratio.py)

From this folder run `python ratio.py` with NumPy and python-flint installed.

Rahil Banthia
