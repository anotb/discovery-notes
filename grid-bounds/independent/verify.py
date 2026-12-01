"""Direct complex-voltage interval verification of both IEEE-39 SAD endpoints."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import re

from flint import arb, arb_mat, acb, acb_mat, fmpq, ctx


HERE=Path(__file__).resolve().parent
INPUT=HERE.parent/'epri39-sad'/'pglib_opf_case39_epri__sad.m'
HASH='143d33e027ade55bb189401229793e9b7fd983c885a226ddc8495424321ae8c2'
ctx.prec=384


def rational(x):
    a=Fraction(str(x))
    return fmpq(a.numerator,a.denominator)


def load():
    raw=INPUT.read_bytes()
    assert sha256(raw).hexdigest()==HASH
    lines=re.sub(r'%[^\n]*','',raw.decode())
    def matrix(key):
        body=re.search(r'\bmpc\.'+key+r'\s*=\s*\[(.*?)\]',lines,re.S)[1]
        return [[rational(s) for s in row.split()] for row in body.split(';') if row.strip()]
    buses,gens,lineset,cost=[matrix(k) for k in ('bus','gen','branch','gencost')]
    base=rational(re.search(r'mpc.baseMVA\s*=\s*([^;]+)',lines)[1].strip())
    previous=(HERE/'v21.07.m').read_bytes()
    assert sha256(previous).hexdigest()=='f82a18dd8a52fdfecc0bfae1da6cbee9ee3b9e2076c86535582802b3330516e9'
    numeric23=(base,buses,gens,lineset,cost)
    lines=re.sub(r'%[^\n]*','',previous.decode())
    assert numeric23==(rational(re.search(r'mpc.baseMVA\s*=\s*([^;]+)',lines)[1].strip()),
                       *(matrix(k) for k in ('bus','gen','branch','gencost')))
    assert len(buses)==39 and len(gens)==len(cost)==10 and len(lineset)==46 and base==100
    assert len(set(b[0] for b in buses))==len(buses)
    assert all(b[11]>=b[12]>0 for b in buses)
    assert all(g[7]==1 and g[8]>=g[9] and g[3]>=g[4] for g in gens)
    ids={int(b[0]):i for i,b in enumerate(buses)}
    Y=acb_mat(len(buses),len(buses))
    for i,b in enumerate(buses):
        Y[i,i]=acb(arb(b[4]/base),arb(b[5]/base))
    edges=[]
    for ln in lineset:
        i,j=ids[int(ln[0])],ids[int(ln[1])]
        tap=ln[8] or fmpq(1)
        assert ln[9]==0 and tap>0 and ln[10]==1 and ln[5]>0
        assert -90<ln[11]<=ln[12]<90
        y=1/acb(arb(ln[2]),arb(ln[3]))
        c=acb(0,arb(ln[4]/2))
        # I_from = (y/tap)*(V_from/tap - V_to) + (j b/2)*V_from/tapÂ².
        # I_to = y*(V_to - V_from/tap) + (j b/2)*V_to.
        ff,ft,tt=(y+c)/tap**2,-y/tap,y+c
        edges.append((i,j,ff,ft,tt,ln[5],ln[11],ln[12]))
        Y[i,i]+=ff; Y[i,j]+=ft; Y[j,i]+=ft; Y[j,j]+=tt
    return base,buses,gens,cost,edges,Y,ids


def lower(net):
    base,buses,gens,cost,edges,Y,ids=net
    n=len(buses)
    raw=(HERE.parent/'epri39-sad'/'certificate.json').read_bytes()
    w=json.loads(raw)
    den=w['denominator'];scale=w['objective_scale']
    q=lambda t:fmpq(t,den)
    lam=[acb(arb(q(p)),arb(q(v))) for p,v in w['balance']]
    const=arb(0)
    K=acb_mat(n,n)
    def power(row,col,co,admittance):
        K[col,row]+=(co*admittance).conjugate()
    for i,b in enumerate(buses):
        l,u=[q(r[i]) for r in w['voltage']]
        assert l>=0 and u>=0
        const+=l*b[12]**2-u*b[11]**2-(lam[i].real*b[2]+lam[i].imag*b[3])/base
        K[i,i]+=u-l
        for j in range(n):
            power(i,j,-lam[i],Y[i,j])
    for g,c in zip(gens,cost):
        assert c[0]==2 and c[3]==3 and c[4]==0
        gp=arb(c[5])/scale+lam[ids[int(g[0])]].real/base
        gq=lam[ids[int(g[0])]].imag/base
        const+=min(gp*g[9],gp*g[8])+min(gq*g[4],gq*g[3])+c[6]/scale
    for k,(i,j,a,b,d,limit,minang,maxang) in enumerate(edges):
        for side,(u,v,h) in enumerate([(i,j,a),(j,i,d)]):
            p,r=w['thermal'][k][side]
            multiplier=acb(arb(q(p)),arb(q(r)))
            const-=abs(multiplier)*limit/base
            power(u,u,multiplier,h);power(u,v,multiplier,b)
        lm,hm=map(q,w['angle'][k]); assert lm>=0 and hm>=0
        # Preserve the true trigonometric branch constraints in interval arithmetic.
        low=(arb(minang)*arb.pi()/180).tan()
        high=(arb(maxang)*arb.pi()/180).tan()
        K[j,i]+=acb(lm*low-hm*high,lm-hm)
    live={int(g[0]) for g in gens if any(g[j]!=0 for j in (3,4,8,9))}
    fixed=[i for i,b in enumerate(buses) if int(b[0]) not in live]
    cuts=set()
    for key,val in w['current_secants'].items():
        i=int(key); assert i in fixed and val>=0
        cuts.add(i);mu=q(val)
        b=buses[i]; l=b[12]**2;u=b[11]**2
        coeff=mu*(b[2]**2+b[3]**2)/(base**2*l*u)
        const-=coeff*(l+u);K[i,i]+=coeff
        nz=[j for j in range(n) if Y[i,j]!=0]
        for j in nz:
            for k in nz: K[j,k]+=mu*Y[i,j].conjugate()*Y[i,k]
    zero=[i for i in fixed if not (buses[i][2] or buses[i][3])]
    assert set(fixed)-set(zero)==cuts
    keep=[i for i in range(n) if i not in zero]
    assert len(keep)==29
    block=lambda r,c: acb_mat([[Y[i,j] for j in c] for i in r])
    M=-block(zero,zero).solve(block(zero,keep))
    T=acb_mat(n,len(keep))
    for k,j in enumerate(keep):T[j,k]=1
    for m,i in enumerate(zero):
        for k in range(len(keep)):T[i,k]=M[m,k]
    K=(K+K.conjugate().transpose())/2
    H=T.conjugate().transpose()*K*T
    # Instead of the supplied real Cholesky factor and Gershgorin perturbation,
    # use a complex Hermitian LDL decomposition with interval pivots.
    delta=q(w['psd_shift_numerator'])
    B=acb_mat(H)
    for j in range(len(keep)):B[j,j]+=delta
    piv=[]
    for k in range(len(keep)):
        v=B[k,k].real
        assert v>0,('nonpositive pivot',k,v)
        piv.append(float(v.lower()))
        for j in range(k+1,len(keep)):
            m=B[j,k].conjugate()/v
            for i in range(j,len(keep)):B[i,j]-=B[i,k]*m
    L=scale*(const-delta*sum(buses[i][11]**2 for i in keep))
    floor=int((L*10**7).floor().unique_fmpz())
    old=rational('315615711871070303747664317081874614685776993613401114365867100867366297289830186821784437234691/2127696942710095195986107868799909547595576335729082274663909965317750000000000000000000000')
    assert arb(old)<=L,('independent alternative bound must dominate the claimed endpoint',L,old)
    return dict(exact_lower_claim=str(old),independent_lower_floor_seven_places=floor,
                independent_lower_interval=str(L),min_LDL_pivot_lower=min(piv),
                eliminated=[int(buses[i][0]) for i in zero],fixed_PQ=[int(buses[i][0]) for i in sorted(cuts)],
                weighted_secant_count=sum(z>0 for z in w['current_secants'].values()),
                aggregate_shift=str(delta),certificate_sha256=sha256(raw).hexdigest())


def upper(net, perturb=None):
    base,buses,gens,cost,edges,Y,ids=net
    n=len(buses)
    fn=HERE/'upper-center.json'
    txt=json.loads(fn.read_text())
    c=[rational(v) for v in txt['c'].split()]
    if perturb:
        bus_id,dv=perturb
        assert int(bus_id) in range(30,40)
        c[1+ids[bus_id]]+=dv
    r=rational(txt['r'])
    gmap={ids[int(g[0])]:k for k,g in enumerate(gens)}
    assert len(gmap)==len(gens)
    fixed=[i for i in range(n) if i not in gmap]
    unknowns=[('y',38)]+[a for i in range(29) for a in [('x',i)]+([('y',i)] if i else [])]
    assert len(unknowns)==2*len(fixed)==58
    assert {1+i if tag=='x' else n+i for tag,i in unknowns}==set(map(int,txt['s'].split()))
    def vac(extra):
        v=[acb(arb(c[1+i]),arb(c[n+i]) if i else 0) for i in range(n)]
        for tag,i in unknowns:
            v[i]+= acb(extra) if tag=='x' else acb(0,extra)
        return acb_mat([[z] for z in v])
    def jac(V):
        cur=Y*V
        J=arb_mat(len(unknowns),len(unknowns))
        for eq,i in enumerate(fixed):
            for col,(tag,k) in enumerate(unknowns):
                a=cur[i,0].conjugate() if i==k else acb(0)
                b=V[i,0]*Y[i,k].conjugate()
                d=a+b if tag=='x' else acb(0,1)*(a-b)
                J[2*eq,col]=d.real;J[2*eq+1,col]=d.imag
        return J
    def mismatch(V0):
        cur=Y*V0
        F=arb_mat(58,1)
        for m,i in enumerate(fixed):
            value=V0[i,0]*cur[i,0].conjugate()+acb(arb(buses[i][2]/base),arb(buses[i][3]/base))
            F[2*m,0]=value.real;F[2*m+1,0]=value.imag
        return F
    if perturb:
        # Floating-point updates merely choose a candidate center. Its exact
        # decimal values are re-tested with an interval fixed-point proof below.
        for _ in range(2):
            V0=vac(arb(0));step=jac(V0).solve(mismatch(V0))
            for j,(tag,i) in enumerate(unknowns):
                c[1+i if tag=='x' else n+i]-=rational(float(step[j,0]))
    V0=vac(arb(0)); box=vac(arb(0,r)); F=mismatch(V0)
    C=jac(V0).inv()
    eye=arb_mat(58,58)
    for i in range(58):eye[i,i]=1
    residual=C*F; gap=eye-C*jac(box)
    contraction=max(sum(abs(gap[i,j]) for j in range(58)) for i in range(58))
    move=max(abs(residual[i,0]) for i in range(58))
    assert move+r*contraction<r and contraction<1,(r,move,contraction)
    # A posteriori Banach radius improves direct enclosure of the slack-bus
    # generation cost without using the publisher's auxiliary cost variables.
    local_radius=((move/(1-contraction))*rational('1.001')).upper()
    box=vac(arb(0,local_radius))
    cur=Y*box
    objective=arb(0);max_secant_slack=0.;min_secant_slack=float('inf')
    min_voltage_slack=float('inf');min_generator_slack=float('inf');min_thermal_slack=float('inf');min_angle_slack=float('inf')
    for i,b in enumerate(buses):
        vm=abs(box[i,0]); vv=vm**2
        assert vm>=b[12] and vm<=b[11],('voltage',i,vm)
        min_voltage_slack=min(min_voltage_slack,float((vm-b[12]).lower()),float((b[11]-vm).lower()))
        inj=box[i,0]*cur[i,0].conjugate()*base+acb(arb(b[2]),arb(b[3]))
        if i in gmap:
            g,cc=gens[gmap[i]],cost[gmap[i]]
            assert inj.real>=g[9] and inj.real<=g[8] and inj.imag>=g[4] and inj.imag<=g[3],('gen',i,inj)
            min_generator_slack=min(min_generator_slack,*[float(sl.lower()) for sl in [inj.real-g[9],g[8]-inj.real,inj.imag-g[4],g[3]-inj.imag]])
            objective+=cc[4]*inj.real**2+cc[5]*inj.real+cc[6]
        elif b[2] or b[3]:
            l,u=b[12]**2,b[11]**2
            slack=(b[2]**2+b[3]**2)*(l+u-vv)/(base**2*l*u)-abs(cur[i,0])**2
            assert slack>0,('secant contradiction at feasible witness',i,slack)
            max_secant_slack=max(max_secant_slack,float(slack.upper()))
            min_secant_slack=min(min_secant_slack,float(slack.lower()))
    theta=[(box[i,0].imag/box[i,0].real).atan()*180/arb.pi() for i in range(n)]
    assert all(box[i,0].real>0 for i in range(n))
    for i,j,ff,ft,tt,limit,lo,hi in edges:
        ang=theta[i]-theta[j]
        assert ang>=lo and ang<=hi,('physical phase',i,j,ang)
        min_angle_slack=min(min_angle_slack,float((ang-lo).lower()),float((hi-ang).lower()))
        for u,v,a in [(i,j,ff),(j,i,tt)]:
            s=box[u,0]*(a*box[u,0]+ft*box[v,0]).conjugate()*base
            assert abs(s)<=limit,('thermal',u,v,s)
            min_thermal_slack=min(min_thermal_slack,float((limit-abs(s)).lower()))
    published_upper=rational('305545109492533779404907163773309005822421663427580292410857380122943678573681784592326081/2059749000972758104173443634837758850939150872741549453396253213634321245536256000000')
    assert perturb or objective<published_upper and objective>rational('148335')
    return dict(feasible_box_extract_sha256=sha256(fn.read_bytes()).hexdigest(),objective_interval=str(objective),
                upper_ceiling_six_places=int((objective.upper()*10**6).ceil().unique_fmpz()),
                contraction_upper=float(contraction.upper()), center_move_pu_upper=float(move.upper()),
                radius_pu=str(r),localized_radius_pu_upper=float(local_radius.upper()),
                minimum_voltage_slack_pu=min_voltage_slack,minimum_generator_slack=min_generator_slack,
                minimum_branch_slack_MVA=min_thermal_slack,minimum_angle_slack_degrees=min_angle_slack,
                secant_slack_pu2=[min_secant_slack,max_secant_slack])


if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions must be enabled')
    model=load()
    lo=lower(model);print('lower',lo,flush=True)
    hi=upper(model);print('upper',hi,flush=True)
    samples=[]
    for gen_bus,sign in [(30,-1),(32,1),(35,-1),(37,1),(38,-1),(39,1)]:
        perturb=(gen_bus,fmpq(sign,10**9))
        sample=upper(model,perturb)
        samples.append(dict(bus=gen_bus,real_voltage_change=str(perturb[1]),
                            secant_slack_bounds=sample['secant_slack_pu2'],
                            objective_interval=sample['objective_interval'],
                            contraction=sample['contraction_upper']))
    print('Separate feasible-voltage sample checks:',len(samples))
    assert lo["independent_lower_floor_seven_places"] >= 1483367793631
    assert hi["upper_ceiling_six_places"] <= 148340943166
    print("Verified interval: 148336.7793631 <= optimum <= 148340.943166 USD/h")
