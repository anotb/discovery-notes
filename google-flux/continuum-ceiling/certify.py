"""Certify an all-real-time continuous path bound and the nine-layer path probability.

Requires Python 3.11+ and python-flint 0.9.0. All bounds/claims use integer or
Arb ball arithmetic; the final printed decimals are interval enclosures.
"""
from collections import defaultdict
from flint import acb, arb, arb_poly, ctx, fmpz_mat, fmpz_mod_poly_ctx, fmpz_poly


ctx.prec = 768
ctx.threads = 1
if not __debug__:
    raise RuntimeError("Run without -O so the certificate assertions are checked.")


def mask(labels):
    return sum(1 << (i//2) for i in labels)


def adjacent(x, y):
    return [(a, b) for a, b in ((x+1,y), (x-1,y), (x,y+1), (x,y-1))
            if 0 <= a < 7 and 0 <= b < 5]


def path(word):
    pending = [(0,2)]
    seen = set(pending)
    while pending:
        x, y = pending.pop()
        for a, b in adjacent(x, y):
            nxt = (2*a-x, 2*b-y)
            if nxt not in seen and word & mask([5*a+b]):
                seen.add(nxt)
                pending.append(nxt)
    return (6,2) in seen


faces = [mask(5*a+b for a,b in adjacent(x,y)) for x in (1,3,5) for y in (1,3)]
words = [0]
for face in faces:
    words += [v ^ face for v in words]
assert len(set(words)) == len(words) == 64
event = [i for i,w in enumerate(words) if path(w)]
diagonal = [7*(17-2*w.bit_count()) for w in words]
# K = -5 H, omitting the constant star energy. The six independent faces give
# all 64 states in the vacuum sector; plaquette j toggles index bit j.
K = fmpz_mat([[diagonal[i] if i==j else (5 if (i^j).bit_count()==1 else 0)
               for j in range(64)] for i in range(64)])


def shell_amplitudes(r):
    # r=tan(theta/2) and the amplitude for a particular k-face subset is
    # cos(theta/2)^(6-k) sin(theta/2)^k, including all configurations.
    return [r**k / (1+r*r)**3 for k in range(7)]


def cert_angle():
    # Derivative of ReCirq's finite 5x4 mean-field energy for h=7/5.
    # q' decreases on [0,1] and q'(1)=18>0, so the stationary point is unique.
    q = fmpz_poly([-15,168,0,-70,15])
    roots = [z.real for z,m in q.complex_roots() if z.imag.contains(0) and 0 < z.real < 1]
    assert len(roots)==1 and q(0)<0<q(1)
    return roots[0]


def kernels():
    ch = K.charpoly()
    assert ch.gcd(ch.derivative()) == fmpz_poly([1])
    factors = [(f,m) for f,m in ch.factor()[1] if f.degree() == 24]
    assert len(factors) == 1 and factors[0][1] == 1
    p = factors[0][0]
    assert ch % p == 0
    # Independent small-prime witnesses. Irreducible mod 31 implies irreducible
    # over Q. The (1,23) mod 233 gives a 23-cycle by Dedekind's theorem.
    assert fmpz_mod_poly_ctx(31)(p.coeffs()).is_irreducible()
    fp = fmpz_mod_poly_ctx(233)
    reduced = fp(p.coeffs())
    linear = fp([82,1])
    q23, rem = divmod(reduced, linear)
    assert rem == fp.zero() and q23.degree()==23 and q23.is_irreducible()
    roots = sorted([z.real for z,m in p.complex_roots() if m == 1 and z.imag.contains(0)],
                   key=lambda z: float(z.mid()))
    assert len(roots) == p.degree() and all(a < b for a,b in zip(roots, roots[1:]))
    dp = arb_poly(p.derivative())
    # Q(z) = (p(z) I - p(K))/(zI-K), applied to all seven Hamming shell
    # indicators. Each coefficient is an exact integer matrix. The final exact
    # p(K) E == 0 assertion proves these shell states have support only on this
    # 24-root factor; all other eigenspaces contribute exactly zero.
    source = fmpz_mat([[int(i.bit_count()==k) for k in range(7)] for i in range(64)])
    current = source
    polynomial = {(i,k): [] for i in event for k in range(7)}
    deg = p.degree()
    for j in reversed(range(deg)):
        for key, coeff in polynomial.items():
            coeff.append(current[key[0],key[1]])
        current = K*current + p[j]*source
    assert current == fmpz_mat(64,7)
    polys = {key:arb_poly(list(reversed(coeff))) for key,coeff in polynomial.items()}
    out = defaultdict(list)
    for z in roots:
        denom = dp(z)
        assert not denom.contains(0)
        for i in event:
            out[i].append([polys[i,k](z)/denom for k in range(7)])
    return out, deg, ch


def time_uniform(projections, r):
    amps = shell_amplitudes(r)
    vectors = [[sum((a*b for a,b in zip(amps, shell)), arb(0))
                for shell in projections[i]] for i in event]
    word_triangle = sum(sum(abs(x) for x in v)**2 for v in vectors)
    cols = list(zip(*vectors))
    gram = [[sum(a*b for a,b in zip(col1,col2)) for col2 in cols] for col1 in cols]
    gram_triangle = sum(abs(v) for row in gram for v in row)
    # A fixed sign witness for the unit-modulus phase relaxation. The proof checks
    # its upper bound from scratch, independently of how the witness was found.
    sign = [-1,1,-1,1,1,1,-1,-1,-1,1,-1,-1,1,-1,-1,-1,1,1,1,-1,-1,1,-1,1]
    dual = [sign[i]*sum(c*g for c,g in zip(sign,row)) for i,row in enumerate(gram)]
    # L = diag(dual) - G has L sign = 0 identically. A positive-definite
    # leading principal minor therefore implies full L is positive semidefinite.
    n = len(sign)-1
    left, diag = [[arb(0) for _ in range(n)] for _ in range(n)], []
    for i in range(n):
        pivot = dual[i]-gram[i][i] - sum(left[i][k]**2*diag[k] for k in range(i))
        assert pivot > 0, ("nonpositive/indeterminate LDL pivot", i, pivot)
        diag.append(pivot)
        for j in range(i+1,n):
            left[j][i] = (-gram[j][i] - sum(left[j][k]*left[i][k]*diag[k] for k in range(i)))/pivot
    return word_triangle, gram_triangle, sum(dual)


def digital(r, steps=9):
    shell = shell_amplitudes(r)
    psi = [acb(shell[i.bit_count()]) for i in range(64)]
    assert type(steps) is int and steps > 0
    dt = arb(27)/(10*steps)
    c = dt.cos()
    s = acb(0,dt.sin())
    phases = [acb(0,dt*d/5).exp() for d in diagonal]
    history = []
    for step in range(steps+1):
        history.append(sum((abs(psi[i])**2 for i in event), arb(0)))
        if step == steps:
            break
        for j in range(6):
            psi = [c*psi[i] + s*psi[i^(1<<j)] for i in range(64)]
        psi = [phase*amp for phase,amp in zip(phases,psi)]
    return history, sum((abs(v)**2 for v in psi),arb(0))


def decimal_bounds(ball, digits=17):
    mid,rad,exp = ball.mid_rad_10exp(digits)
    return f"[{mid-rad}, {mid+rad}] * 10^({exp})"


if __name__ == "__main__":
    r = cert_angle()
    projections, degree, charpoly = kernels()
    print("configurations",len(words),"connecting configurations",len(event),
          "supported eigenvalues",degree, "charpoly factor degrees/multiplicities",
          [(f.degree(),m) for f,m in charpoly.factor()[1]],flush=True)
    word, gram, ceiling = time_uniform(projections, r)
    history, norm = digital(r)
    observed=history[-1]
    assert norm.contains(1)
    assert word < arb(2525) / 100000000
    assert gram < arb("0.000022640446262978")
    assert arb("0.000022352370406610835819") < ceiling < arb("0.000022352370406610835820")
    assert observed > arb(14382) / 1000000
    print("theta",decimal_bounds(2*r.atan()),"r", decimal_bounds(r))
    print("mod 31 degree 24 irreducible; mod 233 degrees 1 + 23")
    print("word triangle",decimal_bounds(word),"Gram triangle",decimal_bounds(gram),
          "all-time supremum",decimal_bounds(ceiling),"digital",decimal_bounds(observed),
          "digital/supremum",decimal_bounds(observed/ceiling),flush=True)
    for step,prob in enumerate(history):
        print("step",step,"digital",decimal_bounds(prob),"ratio",decimal_bounds(prob/ceiling))
    # Explicitly cover rounded or numerical optimization of the notebook angle.
    # Use a small closed rational interval that contains the ideal root and
    # scipy.optimize's 0.17868203085819057 returned in this workspace.
    theta_interval = arb(178682,1)/1000000
    r_interval = (theta_interval/2).tan()
    assert r_interval.contains(r)
    word_window, gram_window, ceiling_window = time_uniform(projections,r_interval)
    # A direct complex-ball circuit on a wide interval loses precision through
    # repeated dependencies. A Lipschitz estimate uses the exact WALA overlap
    # cos(delta/2)^6 to control any final projector probability by trace distance.
    delta = abs(theta_interval - 2*r.atan()).abs_upper()
    # |P(theta)-P(theta0)| <= sqrt(1-cos(delta/2)^12) <= sqrt(3/2)*|delta|.
    loss = (arb(3)/2).sqrt()*delta
    assert word_window < arb(2530)/100000000 and observed-loss > arb(14380)/1000000
    assert all(v-loss > ceiling_window for v in history[1:])
    assert (observed-loss)/ceiling_window > 643
    assert min(v.lower() for v in history[1:])-loss > 128*ceiling_window
    print("angle-window word triangle",decimal_bounds(word_window),"Gram triangle",decimal_bounds(gram_window),
          "phase bound",decimal_bounds(ceiling_window),"digital lower",decimal_bounds((observed-loss).lower()),
          "ratio lower",decimal_bounds(((observed-loss)/ceiling_window).lower()),flush=True)
