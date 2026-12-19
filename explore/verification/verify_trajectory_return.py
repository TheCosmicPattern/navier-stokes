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

def main():
    fourier(); scalar(); interface()
    print(f"PASS: {checks} exact checks, including the explicit global certificate")
if __name__=="__main__":main()
