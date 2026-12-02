# How much more heat energy can a pulse deliver than steady power?

On a fixed time window, let a device start at ambient and respond to applied power through a positive mixture of exponential cooling kernels. Give the pulse and the constant-power input the same peak-temperature allowance. The most extra energy the pulse can deposit, over all such devices and pulse shapes, is **29.8425607526%**. A single cooling time is extremal. This energy result puts no limit on instantaneous power. Its numerator is the time integral of power. An electrical charge constraint would instead prescribe the time integral of current.

Write $L$ for the unique positive solution of $e^L=1+L+L^2$, approximately 1.7932821329. The exact ratio is

$$
C=(1+1/L)(1-e^{-L})=1.29842560752563911948ldots.
$$

For a window of length $D$, an extremal device has cooling time $D/L$. Power first fills the thermal capacity through a short pulse and then replaces the heat lost to cooling. As the initial pulse shortens, its energy approaches the full thermal capacity and its peak power increases. This is an ideal upper limit for prescribed energy and a cold start.

## Reduction to a product of two step responses

Use a unit window. Write the impulse response as $K(t)=int e^{-lambda t},mu(dlambda)$ with $mu$ positive and $0<int_0^1 K<infty$. One can also include a positive instantaneous response, represented by a point mass at zero. The positive convolution inverse of the first kind, $R$, satisfies $K*R=1$. Here $1$ denotes the constant function on positive time. Its Laplace transform is $widehat R(z)=1/(zwidehat K(z))$. It too consists of a positive completely monotone kernel and a possible initial point mass. This reciprocal relation is established in the theory of Sonine kernels and in linear viscoelasticity. [Hanyga, convolution equations for completely monotone kernels](https://arxiv.org/abs/2106.07946)

Let $A=K([0,1])$ and $B=R([0,1])$, writing ordinary functions as densities. Unit constant power has peak $A$. If a nonnegative power $p$ gives temperature $T=K*ple1$, then $int_0^t p=(R*T)(t)le R([0,t])$, so the deposited energy is at most $B$. To approach $B$, prescribe a temperature rising linearly from zero to one in the first $epsilon$ units of time and choose $p=R*T'$. This nonnegative input realizes the requested temperature since $K*R=1$. Its energy through time one is the average of $R([0,1-u])$ over $0le uleepsilon$, which tends to $B$. Thus the optimal-to-constant energy ratio is exactly $AB$.

For the extremal example $K(t)=e^{-Lt}$, the reciprocal is $R=delta_0+L$. This gives $AB=C$. The response with $K$ and $R$ exchanged gives the same product when instantaneous response is admitted. The argument below proves that every other positive cooling spectrum has a smaller product, up to time and amplitude rescaling.

The dimensional statement is
$$
1le rac{K([0,D])R([0,D])}{D}le C.
$$
The lower inequality follows by integrating $K*R=1$ up to $D$. In the viscoelastic setting this product is the creep compliance at time $D$ multiplied by the mean relaxation modulus over $[0,D]$ for the same linear material, allowing the corresponding instantaneous terms.

## Pairing the spectral moments

Fix $s=311/125$. Weight the rate $lambda$ of $K$ in proportion to $mu(dlambda)/(s+lambda)$ and set $X=s/(s+lambda)$. An instantaneous part of the kernel gives weight at $X=0$. The total weight before normalization is $widehat K(s)$. Define $Y$ the same way from $R$. Both variables lie in $[0,1]$. The product of their moment series is particularly simple:
$$
mathbb Erac{1}{1-zX};mathbb Erac{1}{1-zY}
=rac{widehat K(s(1-z))widehat R(s(1-z))}
       {widehat K(s)widehat R(s)}
=rac1{1-z}.
$$
The identity holds for $|z|<1$. In particular, $sum_{j=0}^{n}mathbb E[X^j]mathbb E[Y^{n-j}]=1$.

Define $g(x)=(1-e^{-s(1-x)/x})/(1-x)$, extended by $g(0)=1, g(1)=s$. The desired product is
$$
AB=rac1s mathbb E[g(X)]mathbb E[g(Y)].
$$
Only three moments are needed to bound it. Let $x=mathbb E[X]$, $y=1-x$. Write its next moments in the form
$$
m_2=x^2+xyq,qquad
m_3=x(x+yq)^2+xyq(1-q)r,qquad 0le q,rle1.
$$
The first formula uses $0lemathrm{Var}(X)le xy$. The second uses $m_2^2/xle m_3le m_2-(x-m_2)^2/y$, by Cauchy–Schwarz with weights $X$ and $1-X$. Endpoint cases follow by continuity. The coefficient identities give the moments of $Y$ by replacing $(x,q,r)$ with $(1-x,1-q,1-r)$.

## Where the numerical constant is proved

Set $u=s/(s+L)$. Let $P$ be the cubic that agrees with $g$ at $0,u,1$ and agrees with $g'$ at $u$. The [interval verifier](exact.py) establishes two inequalities:
- $P(x)ge g(x)$ on the full unit interval, with equality only at those three nodes.
- $mathbb E[P(X)]mathbb E[P(Y)]le s C$ throughout the full three-dimensional moment cube.

For the first inequality, the endpoints use analytic Taylor bounds. At the interior double contact, the program proves $P''>g''$ on an enclosing neighbourhood using interval derivatives. Elsewhere it checks $P(a)>g(b)$ on small intervals $[a,b]$. Both functions are increasing. For $g$ the derivative sign follows from $e^{s t}ge1+s t+s t^2$, $t=(1-x)/x$, since $sge2$.

For the second inequality, substitution of the three moments gives a polynomial of degree at most $(6,4,2)$ in $(x,q,r)$. On each subbox its Bernstein coefficients enclose its range. Symmetry permits $qle1/2$. On 18 boxes, all coefficients of the difference from $sC$ are strictly negative. On the three boxes containing a boundary contact, the difference decreases strictly in $q$, and its restriction to $q=0$ is strictly concave in $x$ between that box and $u$. This restriction is $P(x)[s+(1-s)x]-sC$. At $u$ its value and derivative vanish: $P$ is tangent to $g$, and the corresponding pure-mode product $(1+1/lambda)(1-e^{-lambda})$ has its unique maximum at $lambda=L$. Thus equality is possible only at $q=0, x=u$ or the exchanged point. The zero-variance spectral measure is a single exponential; exchanging it with its convolution inverse gives the other case above.

The only nonrational coefficients in this finite proof come from $L$ and the Hermite data. The verifier encloses them using Arb ball arithmetic, while the change from powers to Bernstein coefficients uses rational arithmetic. To replay from this directory:

```sh
python -m pip install numpy sympy python-flint
python exact.py
```
