"""Lower bound on worst-case regret of constant current for a finite two-pole kernel."""
from decimal import Decimal as D, getcontext
getcontext().prec=65

def bound(fast,slow,weight):
    # Unit current at t=1 gives the numerator, exactly.
    fast_term=(1-(-fast).exp().next_plus()).next_minus()
    slow_term=((1-(-slow).exp().next_plus()).next_minus()/slow).next_minus()
    value=(fast_term+(weight*slow_term).next_minus()).next_minus()
    # For J=c exp(-weight*t/2), choose c=1/Q and use
    # J^2 + weight * integral J^2 = 1/Q^2 pointwise.
    Q=(2*(1-(-weight/2).exp().next_plus()).next_minus()/weight).next_minus()
    margin=((fast-weight)/fast).next_minus()
    return (((value*Q).next_minus()*Q).next_minus()*margin).next_minus()

def shorter_span():
    # Exact mode response to unnormalized I(t)=exp(-r*t/2) is
    # (exp(-r*t)-exp(-lambda*t))/(lambda-r). Bound its peak on each cell.
    f,b,k,r=D(100),D('.02'),D('1.245'),D('1.2054')
    n=16384
    rates=[r,f,b]
    decay=[(-x/n).exp() for x in rates]
    lo=[D(1)]*3
    hi=[D(1)]*3
    peak=D(0)
    for _ in range(n):
        future=[(a*d.next_minus()).next_minus() for a,d in zip(lo,decay)]
        tf=((hi[0]-future[1]).next_plus()/(f-r)).next_plus()
        tb=((hi[2]-future[0]).next_plus()/(r-b)).next_plus()
        peak=max(peak,((f*tf).next_plus()+(k*tb).next_plus()).next_plus())
        lo=future
        hi=[(a*d.next_plus()).next_plus() for a,d in zip(hi,decay)]
    constant=((1-hi[1]).next_minus()+(k*((1-hi[2]).next_minus()/b).next_minus()).next_minus()).next_minus()
    Q=(2*(1-(-r/2).exp().next_plus()).next_minus()/r).next_minus()
    return (((constant*Q).next_minus()*Q).next_minus()/peak).next_minus()

if __name__=='__main__':
    for f,s in [('100000','.00001'),('1000','.002'),('500','.01')]:
        result=bound(D(f),D(s),D('1.226'))
        print(f,s,result)
        assert result>D('1.23765')
    result=shorter_span()
    print('100 .02 nonmatching exponential',result)
    assert result>D('1.2353')
