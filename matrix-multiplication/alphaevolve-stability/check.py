"""Exact tensor and coefficient-growth checks; run with ordinary Python plus NumPy."""
import math
import numpy as np
from formulas import construction, source, google, fetch

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

def integers(table):
    parts = []
    for m in table:
        values = [m.real, m.imag]
        result = [np.rint(16*v).astype(np.int64) for v in values]
        assert all(np.array_equal(a/16, v) for a, v in zip(result, values))
        assert all(np.abs(a).max() <= 256 for a in result)
        parts.append([a.reshape(48, 16) for a in result])
    return parts

def identity(table):
    U,V,W = integers(table)
    out = [np.zeros((16,16,16),dtype=np.int64) for _ in range(2)]
    for i in range(2):
        for j in range(2):
            for k in range(2):
                power = i+j+k
                out[power%2] += (-1 if power in (2, 3) else 1) * np.einsum(
                    "ra,rb,rc->abc", U[i], V[j], W[k], optimize=False)
    expected = np.zeros_like(out[0])
    for i,j,k in np.ndindex(4,4,4):
        expected[4*i+j,4*j+k,4*i+k] = 16**3
    assert np.array_equal(out[0],expected) and not out[1].any()

def squared(table):
    parts=integers(table)
    return [a*a+b*b for a,b in parts]

def exact_weights(table):
    U,V,W=squared(table)
    value = U.sum(1)[:,None]*V.sum(1)[:,None]*W
    # Every nonzero entry is sqrt(2) times an integer after dividing by 16^3.
    assert np.all(value%(2*16**6)==0)
    quot = value//(2*16**6)
    weights = np.array([[math.isqrt(int(n)) for n in r] for r in quot])
    assert np.array_equal(weights**2,quot)
    return weights.reshape(48,4,4)

def comparison(table):
    bits = 42
    lo_max = []
    lo_mean = []
    for t in (table,table[1:]+table[:1],table[2:]+table[:2]):
        U,V,W = squared(t)
        uv = [int(a)*int(b) for a,b in zip(U.sum(1),V.sum(1))]
        lower = [sum(math.isqrt((a*int(b)) << (2*bits)) for a,b in zip(uv,col))
                 for col in W.T]
        q = (2**bits)*(16**3)
        # The strict upper bound for each of the 16 entries differs by <48/q.
        lo_max.append(max(lower)/q)
        lo_mean.append(sum(lower)/(16*q))
    return dict(stationary=lo_max[0], averaging_floor=lo_mean[0], role_floor=min(lo_mean))

def main():
    fetch()
    for key,t in (("Google AlphaEvolve",google()),("DPS25",source("rational")),("DPS26",source("accurate"))):
        identity(t)
        print(key,comparison(t))
    root,states,shifts,advance=construction()
    for t in [root,*states]:identity(t)
    ws=exact_weights(root)
    assert np.array_equal(ws.sum(0), np.full((4,4),16))
    for s in range(4):
        assert np.all(ws[shifts==s].sum(0)==4)
    tensors=[exact_weights(t) for t in states]
    for target in range(4):
        transfer=sum(T[(s+advance)%4==target].sum(0) for s,T in enumerate(tensors))
        assert np.all(transfer==14)
    leaf=tensors[0].sum(0)
    assert np.array_equal(leaf.sum(1),np.full(4,56))
    for s,T in enumerate(tensors):
        assert np.array_equal(T,np.roll(tensors[0],s,axis=2))
    # Directly calculate all 256 entries at depth two, and all 4096 at depth three.
    two = np.einsum("rab,rcd->abcd",ws,np.array([T.sum(0) for T in tensors])[shifts])
    assert np.all(two==224)
    from_state=[]
    for s,T in enumerate(tensors):
        children=np.array([t.sum(0) for t in tensors])[(s+advance)%4]
        from_state.append(np.einsum("rab,rcd->abcd",T,children))
    three=np.einsum("rab,rcdef->abcdef",ws,np.array(from_state)[shifts])
    assert np.all(three==16*14**2)
    print("Verified 48-product identities, four transfers, and all depth-two/three growth entries.")
    print("Depth k growth = (16 sqrt(2)) (14 sqrt(2))^(k-1).")
if __name__ == "__main__":
    main()
