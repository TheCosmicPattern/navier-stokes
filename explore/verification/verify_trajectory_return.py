#!/usr/bin/env python3
"""Exact finite replay of the cutoff-uniform certificate.

No floating point, no dependencies, no disabled checks under -O.
The accompanying proofs establish the stated criteria and regular families;
this replay checks exact finite relations, not arbitrary-data regularity.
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
    # For w₁ = p(s) exp(-2s) C, remove the common exponential from
    # (∂s + Λ²)w₁ + B(w₀,w₀). Keep each polynomial and Fourier coefficient.
    forcing = adv(W,W)
    def residual_coefficients(poly):
        result = []
        for j, coefficient in enumerate(poly):
            derivative = (j+1)*poly[j+1] if j+1 < len(poly) else 0
            term = {k: scalev(v, derivative + (sum(i*i for i in k)-2)*coefficient)
                    for k, v in C.items()}
            result.append(plus(term, forcing if j == 0 else {}))
        return result

    check(residual_coefficients((0,-1)) == [{},{}],"full resonant heat correction")
    # A quadratic perturbation keeps both the initial value and derivative.
    # The residual then has a nonzero linear term on the same Fourier modes.
    check(residual_coefficients((0,-1,1)) == [{},{k:scalev(v,2) for k,v in C.items()},{}],
          "agreement at the initial instant leaves an evolving residual")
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
    for viscosity, dissipation in product(map(F,(1,2,5)), map(F,(0,2,7))):
        equality_load = viscosity**2 * dissipation / 4
        for load in {F(0), F(3), equality_load, equality_load + 1}:
            a, b = viscosity*dissipation/2, 2*load/viscosity
            slack = (a+b)**2 - 4*dissipation*load
            check(slack == (a-b)**2 and (slack == 0) == (load == equality_load),
                  "Young bound and its exact equality load")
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
        else:
            # Both rejected samples have positive diagonal bounds. The
            # direction (c,a) has value a(ab−c²), negative despite those bounds.
            x,y=c,a
            check(a*x*x+b*y*y-2*c*x*y < 0,"joint direction violates the proposed bound")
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

def returned_scenes():
    # Three independent planar nonlinearities and full cross return.
    planes = (
        plus(trig(0,1),dilate(trig(1,0),2)),
        plus(trig(1,2),dilate(trig(2,1),2)),
        plus(dilate(trig(0,2),2),trig(2,0)),
    )
    for W,axis in zip(planes,(2,0,1)):
        C=adv(W,W)
        check(bool(C),"arbitrary amplitude planar self interaction")
        check(all(k[axis]==0 and dot(k,v)==ZERO for k,v in C.items()),
              "plane retained by full projected return")
        for N in (2,17,100):
            s={k:scalev(v,N) for k,v in dilate(W,N).items()}
            check(adv(s,s)=={k:scalev(v,N**3) for k,v in dilate(C,N).items()},
                  "exact nonlinear parabolic scaling")
            fixed_amplitude=dilate(W,N)
            reference=dilate(C,N)
            defect=plus(adv(fixed_amplitude,fixed_amplitude),
                        {k:scalev(v,-N**2) for k,v in reference.items()})
            check(bool(defect) and defect=={k:scalev(v,N*(1-N)) for k,v in reference.items()},
                  "holding velocity amplitude fixed changes the projected equation")
    h=[dilate(W,N) for W,N in zip(planes,(2,11,101))]
    check(all(plus(adv(h[i],h[j]),adv(h[j],h[i])) for i,j in ((0,1),(0,2),(1,2))),
          "distinct planes interact")
    # Retain exact Fourier-critical norm, including occupied destinations.
    from math import isqrt
    def rad(k):
        r=isqrt(n2(k))
        check(r*r==n2(k),"axis pair integer radius")
        return r
    def crit(f):
        # This fixture has exactly one purely imaginary scalar per mode.
        return sum(F(sum(abs(x) for z in v for x in z),rad(k)) for k,v in f.items())
    def amp(f,N):return {k:scalev(v,N) for k,v in f.items()}
    def swap(f,pairs):
        g=dict(f)
        for k,N in pairs:
            for sign in (-1,1):
                p=tuple(sign*x for x in k); q=tuple(N*x for x in p)
                a=f.get(p,(ZERO,)*3); b=f.get(q,(ZERO,)*3)
                g[p]=scalev(b,F(1,N));g[q]=scalev(a,N)
        return cleanup(g)
    def lap(f):return {k:scalev(v,n2(k)) for k,v in f.items()}
    W=plus(amp(trig(1,0),7),amp(trig(2,1),11),amp(trig(0,2),13))
    pairs=(((1,0,0),3),((0,1,0),13),((0,0,1),101))
    tail=plus(dilate(amp(trig(1,0),F(1,7)),3),
              dilate(amp(trig(0,2),F(1,9)),101),
              dilate(amp(trig(2,0),F(1,11)),5))
    data=plus(W,tail); carrier=swap(data,pairs)
    check(swap(carrier,pairs)==data,"involutive swap with occupied destination")
    check(crit(carrier)==crit(data),"critical norm preserved without deletion")
    check(crit(swap(tail,pairs))==crit(tail),"critical tail transported")
    check(swap(lap(data),pairs)!=lap(carrier),"heat generator does not commute")
    check(bool(adv(swap(W,pairs),swap(W,pairs))),"transported pairs interact")
    for k,v in carrier.items():
        check(dot(k,v)==ZERO and carrier[tuple(-x for x in k)]==tuple(conj(z) for z in v),
              "transport retains reality and transversality")
    # Rational strict margin using e^t <= 3^ceil(t) for t >= 0.
    for nu in (F(1,2),F(1),F(7,3)):
        for m in range(1,13):
            aa=[nu*F(j,3*m) for j in range(1,m+1)]
            X=sum(aa,F(0)); beta=X*X/(2*nu)
            t=4*(beta+nu)/nu; c=(t.numerator+t.denominator-1)//t.denominator
            r=nu/(16*3**c); Q=2+int(X*X/(nu*r))
            rr=[Q**j for j in range(m)]
            R=sum((2*aa[i]*aa[j]*rr[i]*rr[j]/(nu*(rr[i]**2+rr[j]**2))
                   for i in range(m) for j in range(i+1,m)),F(0))
            check(R<=X*X/(nu*Q)<r,"all exact pair return moments")
            check(sum((a*a/(2*nu) for a in aa),F(0))+R<=beta+nu,
                  "transport reference budget")
            check(3**c*(r+R)<=nu/8<nu/4,"strict full transport return")
            # Arbitrary-size planar reference constants; b may exceed nu.
            bb=[nu*j for j in range(1,m+1)]
            beta=2*sum(b*b for b in bb)/nu
            t=4*(beta+nu)/nu;c=(t.numerator+t.denominator-1)//t.denominator
            r=nu/(16*3**c);Q=2+int(4*sum(bb)**2/(nu*r))
            R=8/nu*sum((bb[i]*bb[j]*F(1,Q**(j-i)) for i in range(m)
                       for j in range(i+1,m)),F(0))
            check(R<=r and 3**c*(r+R)<=nu/8,"arbitrary-amplitude planar packet envelope")
    # Exact weighted integration algebra: z(t)=s(t)^2-1 with s>0;
    # w=s^-3, w'=-3s' s^-4.  The extra term must remain.
    for s in range(2,20):
        Z=F(s*s-1); a=F(1); w=F(1,s**3); wp=-F(3,s**4)
        Ap,Am,Dp,Dm,Pi=F(3,2),F(1,2),F(7,3),F(2,3),F(-5,7)
        nu=F(2,3); App=-nu*Dp-Pi/2; Amp=-nu*Dm-Pi/2
        Cp=wp*Ap+w*App+nu*w*Dp; Cm=wp*Am+w*Amp+nu*w*Dm
        check(Cp-Cm==wp*(Ap-Am)!=0,"moving coordinate surplus return")
        check(Cp==wp*Ap-w*Pi/2 and Cm==wp*Am-w*Pi/2,"weighted equal pump")
        check(w<=a/(a+Z) and w**4*(a+Z)**5<=a**5,"weighted dissipation and flux domination")
        # Young with optimized constant: x=Y^(1/4), Z=1, K=nu=1.
        x=F(s,8)
        check(x**3-x**4/2<=F(27,32)<1,"enstrophy Young constant")
    for n in (2,3,10,100,1000):
        Z=F(n*n); Y=F(n**6); D=F(n**4); dt=1/Z
        check(D*D==Z*Y and Z*dt==1 and Y*dt/(1+Z)**2<=1 and D*dt/(1+Z)<=1,
              "scalar weighted-budget comparison")
        check(D*dt==n*n,"unweighted comparison fails without PDE return")
    # Both actual chiral readings bound the same cubic flux.
    # Squaring removes radicals without supplying an ordering of the two blocks.
    from itertools import product
    for zp,zm,dp,dm in product(range(8),repeat=4):
        Z,D = zp+zm,dp+dm
        check(16*zp*zm*dp*dm <= Z*Z*D*D,
              "joint chiral gradient product")
    for n in (2,3,10,100,1000):
        Z,D,dt = n*n,n**4,F(1,n*n)
        flux_scale = Z*n*n
        check(flux_scale == n**4 and dt*dt*flux_scale == 1
              and dt*dt*D == 1,
              "half-power time cost in scalar weighted-budget control")
    print("exact scene return: nonlinear planes, reversible occupied-site swaps, all cross budgets, weight-derivative and nonconjugacy twins")


def shell_readings():
    # At t = -log(z)/(2 nu), the actual decay factor of shell m is z**(m*m).
    # Independently solve the two rational evaluation systems; the times need not be uniform.
    from itertools import combinations
    def solve(rows, rhs):
        A = [list(row)+[y] for row,y in zip(rows,rhs)]
        n = len(A)
        for j in range(n):
            pivot = next(i for i in range(j,n) if A[i][j])
            A[j], A[pivot] = A[pivot], A[j]
            q = A[j][j]
            A[j] = [v/q for v in A[j]]
            for i in range(n):
                if i != j:
                    q = A[i][j]
                    A[i] = [v-q*w for v,w in zip(A[i],A[j])]
        return [row[-1] for row in A]

    nodes = [F(1), F(3,4), F(2,3), F(4,9), F(2,7)]
    for shells in combinations(range(1,7),3):
        # Include an occupied shell invisible to H and differently oriented other shells.
        positive = [F(2), F(1,3), F(1,4)]
        negative = [F(2), F(3,2), F(0)]
        energy = [a+b for a,b in zip(positive,negative)]
        helicity = [m*(a-b) for m,a,b in zip(shells,positive,negative)]
        for samples in combinations(nodes,3):
            rows = [[z**(m*m) for m in shells] for z in samples]
            E = [sum(a*b for a,b in zip(row,energy)) for row in rows]
            H = [sum(a*b for a,b in zip(row,helicity)) for row in rows]
            e,h = solve(rows,E),solve(rows,H)
            check(e==energy and h==helicity,"whole irregular E and H observations")
            check([(a+b/m)/2 for m,a,b in zip(shells,e,h)]==positive and
                  [(a-b/m)/2 for m,a,b in zip(shells,e,h)]==negative,
                  "recover both physical chiral energies")

    # At z=1/2 the three shell factors are 256,32,1 in units of 1/512.
    # Balance energy between the curl signs on every occupied shell, so H=0
    # throughout. Do two energy readings identify even the occupied shells?
    def energy_at(spectrum, z):
        return sum(weight*z**(m*m) for m, weight in spectrum.items())
    one_shell, two_shells = {2:255}, {1:31, 3:224}
    z = F(1,2)
    for sample in (F(1), z):
        check(energy_at(one_shell,sample) == energy_at(two_shells,sample),
              "distinct positive shear spectra agree at the supplied times")
    for spectrum, spread in ((one_shell, 0), (two_shells, 31*224*(z-z**9)**2)):
        check(energy_at(spectrum,F(1))*energy_at(spectrum,z*z)-energy_at(spectrum,z)**2 == spread,
              "the additional energy reading measures the spread of decay factors")

def crossing_payments():
    # Scalar exact controls of the level-area identity, not PDE solutions.
    # Rising segments have slope u**3, hence Z' <= Z**3 everywhere.
    from itertools import product
    levels = (F(1,2), F(1), F(2), F(3))
    breaks = (F(1,4), *levels, F(4))
    for values in product(levels, repeat=5):
        legs = [(u,v, (v-u)/u**3 if v>u else F(1))
                for u,v in zip(values,values[1:])]
        charge = F(0)
        occupation = sum((u+v)*dt/2 for u,v,dt in legs)
        for a,b in zip(breaks,breaks[1:]):
            r=(a+b)/2
            up=sum(u<r<v for u,v,dt in legs)
            down=sum(v<r<u for u,v,dt in legs)
            payment=F(0)
            direct=F(0)
            for u,v,dt in legs:
                if u==v:
                    if a<u<=b:
                        payment+=u*dt
                    continue
                x,y=sorted((u,v))
                x=max(x,a); y=min(y,b)
                if x<y:
                    payment+=(y*y-x*x)*dt/(2*abs(v-u))
                    if u<v:
                        direct+=1/x-1/y
            check(up-down==int(values[-1]>r)-int(values[0]>r),
                  "signed passages retain actual endpoints")
            check(up*(1/a-1/b)==direct<=payment,
                  "simultaneous level-set payment of all rising passages")
            charge+=direct
        check(charge<=occupation,"whole passage payment uses the occupied energy once")


def reflection_phase_readings():
    # Direct Fourier coefficients compared with the phase excess in (R).
    for m, a, b, j in product(range(1, 5), range(-2, 3),
                               range(-2, 3), range(-5, 6)):
        z = (F(a), F(b))
        if z == ZERO:
            continue
        t = F(j, 3)
        unit = ((1-t*t)/(1+t*t), 2*t/(1+t*t))
        p = (F(1), F(0))
        for _ in range(m):
            p = mul(p, unit)
        delta = add(z, scale(mul(conj(p), conj(z)), -1))
        direct = m**3 * n2(delta) / 2  # both conjugate frequencies
        phase = scale(conj(mul(z, z)), 1/n2(z))
        excess = m**3 * n2(z) * n2(add(p, scale(phase, -1))) / 2
        check(n2(phase) == 1 and direct == excess, "reflected Fourier phase identity")
    # Exact constrained minimum for the incompatible two-shell shear.
    for A, B, j in product(range(1, 13), range(1, 13), range(-24, 25)):
        x = F(j, 24)
        x0 = F(A, 4*B) if A <= 4*B else F(1)
        bound = A-A*F(A, 8*B) if A <= 4*B else 2*B
        check(A*(1-x)+2*B*x*x >= bound ==
              A*(1-x0)+2*B*x0*x0, "attained two-frequency phase cost")
        if x >= 0:
            # Both two-edge paths pay for the rotation. The shared link
            # pays once. Reversing that incidence changes the minimizing phase.
            w = F(4*B, A)
            links = 4 * 4 * (1-x) + w * 8*x*x
            check(A*links/16 == A*(1-x)+2*B*x*x and min(1, 1/w) == x0,
                  "shared rotation weight from the actual four outside edges")
    # For a real or purely imaginary shear coefficient z, the cross term
    # in |z - exp(-2ik·a) conj(z)|² depends only on cos(2k·a).
    fields = (((1, 0), (0, 1)), ((1, 0), (1, 0)))
    check([n2(z) for z in fields[0]] == [n2(z) for z in fields[1]],
          "same energy on each occupied shell")
    for field, minimizing_x, minimum in zip(fields, (F(1, 32), F(1)), (F(63, 64), F(0))):
        cosines = (minimizing_x, 2 * minimizing_x**2 - 1)
        cost = sum(m**3 * (n2(z) - mul(z, z)[0] * cosine)
                   for m, (z, cosine) in enumerate(zip(field, cosines), 1))
        check(cost == minimum, "attained reflection cost from the stated shear coefficients")
    # At time zero x = 1/32 fixes the real part of the phase. Its other
    # coordinate has square 1023/1024, so neither minimizer is rational.
    from math import isqrt
    check(isqrt(1023)**2 < 1023 and 2/(4 + F(1, 8)) == F(16, 33) < F(63, 64),
          "relation bound and irrational minimizing phases")
    for t in (F(0), F(1, 10**120), F(1, 2), F(1)):
        x, y = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        for sign in (1, -1):
            p = (x, sign*y)
            check(n2(p) == 1, "unit phase")
            # Both modes must use the same centre. The second sees its square.
            cost = n2(add(p, (-1, 0)))/2 + 4*n2(add(mul(p, p), (1, 0)))
            check(cost - F(63, 64) == 16*(x-F(1,32))**2 > 0,
                  "a rational phase was credited with the real minimum")


def main():
    fourier(); scalar(); interface(); multi_reference(); returned_scenes(); shell_readings(); crossing_payments(); reflection_phase_readings()
    print(f"PASS: {checks} exact checks, including the explicit global certificate")
if __name__=="__main__":main()

