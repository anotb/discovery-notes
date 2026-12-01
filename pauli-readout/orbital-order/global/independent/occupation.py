"""Exact signed conjugation by a fermionic mode permutation, in occupation space.

p[j] is the NEW position of OLD mode j. Word[j] and bit j denote the same mode.
Output (sign, Q) means U P U-dagger = sign * Q.
"""
from itertools import permutations, product


def inverse(p):
    return tuple(p.index(j) for j in range(len(p)))


def occupied_permutation(bits,p):
    occupied=[new for old,new in enumerate(p) if (bits>>old)&1]
    sign=(-1)**sum(a>b for i,a in enumerate(occupied) for b in occupied[i+1:])
    return sum(1<<v for v in occupied), sign


def pauli_action(w,bits):
    end=bits
    phase=1
    for j,s in enumerate(w):
        if s in "XY":
            end^=1<<j
        if s in "YZ" and (bits>>j)&1:
            phase=-phase
        if s=="Y":
            phase*=1j
    return end,phase


def conjugate(w,p):
    p=tuple(p)
    assert sorted(p)==list(range(len(w)))
    inv=inverse(p)
    def image(y):
        old,sa=occupied_permutation(y,inv)
        old_flipped,sb=pauli_action(w,old)
        new,sc=occupied_permutation(old_flipped,p)
        return new,sa*sb*sc
    flipped,phase0=image(0)
    axes=[]
    for j in range(len(w)):
        target,phase=image(1<<j)
        assert target==(flipped^(1<<j))
        assert phase in (phase0,-phase0)
        axes.append(("I","Z","X","Y")[2*((flipped>>j)&1)+int(phase!=phase0)])
    new_word="".join(axes)
    sign=phase0/(1j**new_word.count("Y"))
    assert sign in (1,-1)
    return int(sign.real),new_word


def adjacent_stages(p):
    at=list(range(len(p)))
    stages=[]
    for new_position,desired in enumerate(inverse(p)):
        current=at.index(desired)
        while current>new_position:
            current-=1
            at[current],at[current+1]=at[current+1],at[current]
            stages.append(current)
    return stages


def test():
    assert conjugate("XI",(1,0))==(1,"ZX")
    assert conjugate("XY",(1,0))==(-1,"XY")
    assert conjugate("XX",(1,0))==(1,"YY")
    checks=0
    for p in permutations(range(4)):
        transitions=[]
        for start in range(16):
            end=start
            phase=1
            for j in adjacent_stages(p):
                a=(end>>j)&1
                b=(end>>(j+1))&1
                if a and b: phase*=-1
                if a!=b: end^=3<<j
            transitions.append((end,phase))
        for letters in product("IXYZ",repeat=4):
            w="".join(letters)
            sign,q=conjugate(w,p)
            for old_state,(new_state,phase_u) in enumerate(transitions):
                intermediate,phase_w=pauli_action(w,old_state)
                after,phase_u_end=transitions[intermediate]
                check_end,phase_q=pauli_action(q,new_state)
                assert check_end==after and sign*phase_q*phase_u==phase_w*phase_u_end
                checks+=1
    print(f"{checks} exact signed comparisons of U P and Q U across all 4-mode permutations.")
    for w in ("XIII","IIXI","IXYZ","XYII"):
        print((2,0,3,1),w,conjugate(w,(2,0,3,1)))


if __name__=="__main__": test()
