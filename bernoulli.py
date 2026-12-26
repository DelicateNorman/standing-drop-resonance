"""Independent dynamic and kinematic equations on the sphere.

Variables x,z are X^2,Z^2. Time variable u is cosine of phase.
Potential coefficients omit the common factor -omega sin(phase).
"""
from flint import fmpq as Q, fmpq_mpoly_ctx
from math import comb,prod
from pathlib import Path
import json

x,z,u=fmpq_mpoly_ctx.get(("x","z","u")).gens()
E=2*x+z-1
F=E*(7*z-1)
L=[2,4,6,8]

def odd(n):return prod(range(1,2*n,2))
def mean(p):
    return sum(c*Q(odd(i)*odd(j),odd(i+j+1))*Q(comb(k,k//2),2**k)
            for (i,j,k),c in p.terms() if k%2==0)

def grad(p,q):
    a,b=p.derivative("x"),p.derivative("z")
    c,d=q.derivative("x"),q.derivative("z")
    return 4*(x*a*c+z*b*d-(x*a+z*b)*(x*c+z*d))

def lap(p):
    a,b=p.derivative("x"),p.derivative("z")
    return ((2-6*x)*a+(2-6*z)*b+4*x*(1-x)*a.derivative("x")
         +4*z*(1-z)*b.derivative("z")-8*x*z*b.derivative("x"))

def time(p):return p.derivative("u")
def dt(v):return (1-u**2)*time(v)-u*v
def spectral(p,n,temporal=False):
    out=p
    for k in ([0,2,4,6] if temporal else [0]+L):
        if n==k:continue
        d=k*k if temporal else k*(k+1)
        e=n*n if temporal else n*(n+1)
        D=dt(time(out)) if temporal else lap(out)
        out=(D+d*out)*Q(1,d-e)
    return out

def solve(r):
    seeds={2:E*u,4:F*(4*u**3-3*u)}
    h=seeds[2]+r*seeds[4]
    v={2:time(seeds[2])*Q(1,2),4:r*time(seeds[4])*Q(1,4)}
    def flux(v,h):
        return sum(l*(l+1)*h*g-grad(g,h) for l,g in v.items())
    def energy(v,w,extra=False):
        return sum((l+j-2 if extra else 1)*(l*j*p*q+grad(p,q))
                   for l,p in v.items() for j,q in w.items())
    # At second order start with zero shape correction.
    F2=flux(v,h)
    p0={j:-spectral(F2,j)*Q(1,j) for j in L}
    cap=4*h**2+2*grad(h,h)+4*h*lap(h)
    B2=8*(sum(dt(w) for w in p0.values())+
           sum(j*dt(p)*h for j,p in v.items()))+4*(1-u**2)*energy(v,v)+cap
    h2={}
    for j in L:
        a=spectral(B2,j)
        h2[j]=sum(spectral(a,k,True)*Q(j,8*k*k-j*(j-1)*(j+2)) for k in [0,2,4,6])
    m=sum(h2.values())
    w={j:p0[j]+time(h2[j])*Q(1,j) for j in L}
    if time(m)!=F2+sum(j*p for j,p in w.items()):raise ValueError("flux")
    rem=B2+sum(8*dt(time(p))*Q(1,j)+(j-1)*(j+2)*p for j,p in h2.items())
    if lap(rem):raise ValueError("second order pressure")
    # Third order, with zero third shape. Only two angular projections
    # of the third potential enter the two pressure tests.
    F3=flux(w,h)+flux(v,m)+sum(Q(j*(j+1)*(j-2),2)*h*h*p-
          (j-2)*h*grad(h,p) for j,p in v.items())
    cap=(8*h*m+4*grad(h,m)+4*(h*lap(m)+m*lap(h))-
         Q(28,3)*h**3-14*h*grad(h,h)-14*h*h*lap(h)+
         Q(1,2)*(grad(grad(h,h),h)+grad(h,h)*lap(h)))
    vel=2*energy(v,w)+h*energy(v,v,True)
    unsteady=sum(dt(p)*(j*m+Q(j*(j-3),2)*h**2) for j,p in v.items())
    unsteady+=sum(j*h*dt(p) for j,p in w.items())
    B3=cap+4*(1-u*u)*vel+8*unsteady
    return [-mean(seeds[j]*(B3-8*dt(F3)*Q(1,j))) for j in [2,4]]

if __name__=='__main__':
    data=json.loads(Path("coefficients.json").read_text())
    c0,c1,c2,c3,c4=map(Q,data["quartic"])
    for r in [-1,0,1,2]:
        a,b=solve(r)
        if a!=4*c0+3*r*c1+2*r*r*c2+r**3*c3:raise ValueError("first residual")
        if b!=c1+2*r*c2+3*r*r*c3+4*r**3*c4:raise ValueError("third residual")
        print("Bernoulli projections",r,a,b)
