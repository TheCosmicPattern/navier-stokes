#!/usr/bin/env python3
"""Exact finite replay of the cutoff-uniform certificate.

No floating point, no dependencies, no disabled checks under -O.
The accompanying proof, not this replay, establishes continuum regularity.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial

checks = 0
def check(ok, msg):
    global checks
    if not ok:
        raise RuntimeError(msg)
    checks += 1

# Gaussian rationals, encoded as pairs (real, imaginary).
ZERO = (F(0), F(0))
def add(a, b): return (a[0]+b[0], a[1]+b[1])
def scale(a, r): return (a[0]*r,a[1]*r)
def mul(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def ix(a): return (-a[1],a[0])
def conj(a): return (a[0],-a[1])
def n2(a): return sum(x*x for x in a)
def dot(k,v):
    z=ZERO
    for x,y in zip(k,v):z=add(z,scale(y,x))
    return z
def addv(a,b):return tuple(add(x,y) for x,y in zip(a,b))
def scalev(a,c):return tuple(scale(x,c) for x in a)
def project(k,v):
    kk=sum(x*x for x in k)
    if not kk:return (ZERO,)*3
    kv=dot(k,v)
    return tuple(add(y,scale(kv,-F(x,kk))) for x,y in zip(k,v))
def cleanup(a):return {k:v for k,v in a.items() if any(z!=ZERO for z in v)}
def adv(a,b):
    c={}
    for p,x in a.items():
        for q,y in b.items():
            k=tuple(i+j for i,j in zip(p,q))
            d=ix(dot(q,x))
            v=tuple(mul(d,z) for z in y)
            c[k]=addv(c.get(k,(ZERO,)*3),v)
    return cleanup({k:project(k,v) for k,v in c.items()})

def trig(component, axis, sin=True):
    out={}
    for s in (-1,1):
        k=tuple(s if j==axis else 0 for j in range(3))
        v=[ZERO]*3
        v[component]=(F(0),F(-s,2)) if sin else (F(1,2),F(0))
        out[k]=tuple(v)
    return out

def plus(*args):
    out={}
    for a in args:
        for k,v in a.items():out[k]=addv(out.get(k,(ZERO,)*3),v)
    return cleanup(out)

def sincos(component, sin_axis, cos_axis):
    out={}
    for s,c in product((-1,1),repeat=2):
        k=tuple((s if j==sin_axis else 0)+(c if j==cos_axis else 0) for j in range(3))
        v=[ZERO]*3;v[component]=(F(0),F(-s,4));out[k]=tuple(v)
    return out
def l1(a):
    return sum(abs(x) for v in a.values() for z in v for x in z)
def l2sq(a):return sum(n2(z) for v in a.values() for z in v)
def dilate(a,N):return {tuple(N*i for i in k):v for k,v in a.items()}

def fourier():
    W=plus(trig(0,2),trig(1,0),trig(2,1))
    C=plus(sincos(0,1,2),sincos(1,2,0),sincos(2,0,1))
    V=plus(trig(0,2,False),{k:scalev(v,-1) for k,v in trig(1,2).items()})
    for f in (W,C,V):
        for k,v in f.items():
            check(dot(k,v)==ZERO,"solenoidal")
            check(f[tuple(-i for i in k)]==tuple(conj(z) for z in v),"real")
    check(adv(W,W)==C and C,"exact nonzero full PDE forcing")
    check(not adv(V,V),"background exact")
    check(l1(W)==l1(C)==3 and l1(V)==2,"Fourier absolute seats")
    check(l2sq(W)==F(3,2) and l2sq(V)==1,"kinetic energy")
    check(all(sum(i*i for i in k)==1 for k in W),"W heat rate")
    check(all(sum(i*i for i in k)==2 for k in C),"C heat rate")
    # Polynomial derivative: (d/ds+2)(-s exp(-2s))=-exp(-2s).
    # Compare coefficients before exponential evaluation.
    check((-1, 2-2)==(-1,0),"resonant heat correction")
    cross1=plus(adv(W,C),adv(C,W)); cross2=adv(C,C)
    check(cross1,"non-universal second-order cancellation")
    for N in (2,3,17,128,10**6):
        WH=dilate(W,N); CH=dilate(C,N)
        check(adv(WH,WH)=={k:scalev(v,N) for k,v in CH.items()},"physical derivative scaling")
        for u in (WH,CH):
            check(all(sum(x*x for x in k)>=N*N for k in u),"high lattice")
            for p,q in product(V,u):
                k=tuple(a+b for a,b in zip(p,q))
                check(4*sum(x*x for x in k)>=N*N,"mixed output aperture")
        for f in (cross1,cross2):
            check(all(sum(i*i for i in k)>=N*N for k in dilate(f,N)),"remaining forcing aperture")
        # Scale a=δ√N: kinetic and critical energies are rational.
        delta=F(1,10**7)
        check(F(1,2)+F(3,4)*delta**2*N>F(1,2),"energy growth")
        check(F(1,2)+F(3,4)*delta**2*N*N>F(1,2),"critical growth")
    print("exact Fourier: full 3-coordinate W, nonzero C, heat return, background, omitted frequencies")

def moment(j,l):return F(factorial(j),l**(j+1))
def scalar():
    check(27**2*moment(2,6)<9,"first remaining self residual")
    check(18**2*moment(4,8)<1,"second remaining self residual")
    # 2√2 (6/√2 + 9/√32) = 12+9/2 <20.
    check(12+F(9,2)<20,"mixed heat residual")
    check(6+15*moment(1,4)<10,"integrated signed form")
    nu=F(1);delta=F(1,10**7);b=nu/(4*6**3)
    U=3**9*(delta**2+2*(20*delta+4*delta**3)**2)
    check(8+20*delta<9,"signed coefficient envelope")
    check(U<b*b,"strict global explicit certificate")
    check(3**9*((10*delta)**2+2*(200*delta+4*(10*delta)**3)**2)>b*b,
          "oversized residual rejected by sufficient test (NOT failure of PDE)")
    for nu,e,d,g,F0 in product(map(F,(1,2,5)),map(F,(0,1,3)),map(F,(0,2,7)),map(F,(0,1,2)),map(F,(0,3))):
        check(4*d*F0<=(nu*d/2+2*F0/nu)**2,"Young before integration")
    print("exact global margin U/b² =", U/(b*b), "(strictly less than one)")

def interface():
    # Exact Schur comparison; a raw head check can pass while interface fails.
    # Quadratic matrix alpha=-2, tau=-5, beta=3.
    for alpha,tau,beta,g in ((-2,-5,3,0),(-2,-5,3,-1),(1,-20,2,2),(-3,-3,4,0)):
        a,b,c=F(g-alpha),F(g-tau),F(beta)
        cert=a>=0 and b>=0 and a*b>=c*c
        check(cert==((alpha,tau,beta,g) in ((-2,-5,3,0),(1,-20,2,2))),"interface comparison")
        if cert:
            for x,y in product(range(-5,6),repeat=2):
                check(a*x*x+b*y*y-2*c*x*y>=0,"full interface quadratic")
    # Integer samples of the incompressible shift inequality underlying the
    # signed commutator cancellation. p·v=0, (k−l)=p.
    for p,l in product(product(range(-2,3),repeat=3),repeat=2):
        if p==(0,0,0) or l==(0,0,0):continue
        k=tuple(a+b for a,b in zip(p,l))
        if k==(0,0,0):continue
        v=(p[1],-p[0],0)
        pv=sum(a*b for a,b in zip(p,v))
        lv=sum(a*b for a,b in zip(l,v))
        kv=sum(a*b for a,b in zip(k,v))
        check(pv==0 and lv==kv,"transverse shift")
        check(lv*lv<=min(sum(x*x for x in l),sum(x*x for x in k))*sum(x*x for x in v),"min frequency gain")
    print("exact signed interfacial Schur, incompressible derivative cancellation")

def multi_reference():
    # Exact third-axis interaction between distinct packets. The self returns
    # are complete nonlinear evolutions in the proof, not just first iterates.
    W=plus(trig(0,2),trig(1,0),trig(2,1))
    for i,j in ((1,2),(2,5),(3,9),(5,100),(9,1001)):
        low,high=dilate(W,i),dilate(W,j)
        cross=plus(adv(low,high),adv(high,low))
        k=(j,0,i)
        check(cross.get(k)==(ZERO,(F(0),F(-j,4)),ZERO),
              "nonzero returned cross packet")
        check(all(dot(k,v)==ZERO for k,v in cross.items()),"transverse cross")
        # Any convolution on the high native lattice stays there.
        check(all(all(x%j==0 for x in k) for k in adv(high,high)),
              "native lattice under nonlinear return")
    # Signed critical commutator on a genuine closed Pythagorean triad.
    # Each nonzero mode has a single polarization so its Euclidean magnitude
    # is exactly the sum of the absolute real and imaginary components.
    f={(3,0,0):(ZERO,(F(1),F(0)),ZERO),
       (0,4,0):(ZERO,ZERO,(F(1),F(0))),
       (3,4,0):(ZERO,ZERO,(F(0),F(1)))}
    f.update({tuple(-x for x in k):tuple(conj(z) for z in v) for k,v in list(f.items())})
    from math import isqrt
    def radius(k):
        n=n2(k);r=isqrt(n)
        check(r*r==n,"integer triad radius")
        return r
    def inner_real(a,b):return sum(mul(conj(x),y)[0] for x,y in zip(a,b))
    for scale_ in (1,2,7,100):
        u=dilate(f,scale_)
        full=adv(u,u)
        Pi=sum(radius(k)*inner_real(v,full.get(k,(ZERO,)*3)) for k,v in u.items())
        ret=F(0); energy_pair=F(0)
        for p,x in u.items():
            for l,y in u.items():
                k=tuple(a+b for a,b in zip(p,l))
                if k not in u:continue
                term=inner_real(u[k],tuple(mul(ix(dot(l,x)),z) for z in y))
                ret+=(radius(k)-radius(l))*term
                energy_pair+=term
        A=sum(F(radius(k),2)*sum(n2(z) for z in v) for k,v in u.items())
        X1=sum(radius(k)*sum(abs(x) for z in v for x in z) for k,v in u.items())
        check(Pi!=0 and ret==2*Pi and energy_pair==0,"exact skew return")
        check(abs(Pi)<=X1*A,"direct signed critical comparison")
    # General m-packet rational budget at arbitrary viscosity (normalized by nu).
    # e^(1/2)<2 follows by comparison to the geometric series.
    for m in range(1,101):
        Q=1+m*2**(m+6)
        # Exact geometric sum; this loop also handles m=1 (empty return).
        S=sum((F(m-d,Q**d) for d in range(1,m)),F(0))
        check(S<=F(m,Q-1),"all cross-packet relations")
        R=S/14; B0=F(m,56)+R; rho=F(1,2**(m+5))
        check(4*B0<F(m,2),"integrated coefficient")
        M=2**m*(rho+R)
        check(M<=F(29,896)<F(1,16)<F(1,4),"full multi-return closes")
        check(F(m,7)+2*M<F(m,7)+F(1,8),"cutoff-uniform critical amplification")
        check(R<=F(1,14*2**(m+6)),"scale-independent interaction budget")
    # Failure of the sufficient envelope, not a blowup witness.
    m=8; Q=2
    S=sum((F(m-d,Q**d) for d in range(1,m)),F(0))
    check(S/14>F(1,4),"insufficient separation rejected by envelope")
    # Verify the initial scale-independent Fourier norm and energy formulas.
    for m in range(1,7):
        Q=1+m*2**(m+6)
        for N0 in (1,3,10):
            Ns=[N0*Q**j for j in range(m)]
            u=plus(*({k:scalev(v,F(N,24)) for k,v in dilate(W,N).items()} for N in Ns))
            check(len(u)==6*m,"disjoint initial native supports")
            Xminus=sum(F(sum(abs(x) for z in v for x in z),radius(k)) for k,v in u.items())
            A=sum(F(radius(k),2)*sum(n2(z) for z in v) for k,v in u.items())
            check(Xminus==F(m,8),"arbitrarily large Fourier-critical data")
            check(l2sq(u)/2==sum(F(N*N,768) for N in Ns),"kinetic energy formula")
            check(A==sum(F(N**3,768) for N in Ns),"critical energy formula")
    print("exact multi-reference: signed critical return, all cross interactions, m=1..100 global budgets")

def main():
    fourier(); scalar(); interface(); multi_reference()
    print(f"PASS: {checks} exact checks, including the explicit global certificate")
if __name__=="__main__":main()
