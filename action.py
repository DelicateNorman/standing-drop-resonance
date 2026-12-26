"""Averaged action in latitude, azimuth and phase cosines."""
import sympy as S
from math import comb
from functools import cache
R,x,w,y=S.ring("x,w,y",S.QQ)
X,W,Y=S.symbols("x w y")
Q=S.Rational
def QQ(v,i=1):return S.QQ.convert(v)/i
@cache
def ang(i,j):
    if i%2 or j%2:return S.QQ(0)
    return QQ(comb(j,j//2),2**j*(i+1))
def avg(poly):
    return R.zero+sum(ang(i,j)*t*y**k for (i,j,k),t in poly.terms() if i%2==j%2==0)
def inte(poly):
    return sum(S.Rational(t*ang(i,j)*ang(0,k)) for (i,j,k),t in poly.terms())
@cache
def P(e):
    l,m=e
    t=R.from_expr(S.diff(S.legendre(l,X),X,m)*(1-X**2)**(m//2)*S.chebyshevt(m//2,W))
    if e==(2,2):t=t/3
    if e==(4,2):t=QQ(2,15)*t
    return t
@cache
def C(n):return R.from_expr(S.chebyshevt(n,Y))
@cache
def mass(l):return QQ(inte(P(l)**2))
def d(p,q):
    term,rem=divmod(4*(1-w*w)*p.diff(w)*q.diff(w),1-x*x)
    if rem:raise ArithmeticError
    return (1-x*x)*p.diff(x)*q.diff(x)+term
@cache
def M(k,l):return k[0]*l[0]*P(k)*P(l)+d(P(k),P(l))
def W1(l,h,v):return l[0]*avg(P(l)*h*v)
def K1(l,k,h):return avg(M(l,k)*h)
def K2(l,k,h):return QQ(l[0]+k[0]-2,2)*avg(M(l,k)*h*h)
L=[(l,m) for l in [2,4,6,8] for m in [0,4] if m<=l]
a,b=(2,2),(4,2)
def quartic(A,B):
    h=A*P(a)*C(1)+B*P(b)*C(3)
    v=h.diff(y)
    u={a:QQ(A,2)*C(1).diff(y),b:QQ(B,4)*C(3).diff(y)}
    err1={l:W1(l,h,v)-sum(K1(l,k,h)*u[k] for k in u) for l in L}
    W2=sum(QQ(l[0]*(l[0]-3),2)*avg(P(l)*h*h*v)*u[l] for l in u)
    du=sum(K2(l,k,h)*u[k]*u[l] for k in u for l in u)
    err=sum(w1**2/(l[0]*mass(l)) for l,w1 in err1.items())
    kinetic=(8*W2-4*du+4*err)*(1-y*y)
    potential=-QQ(7,3)*h**4+7*h**2*d(h,h)-QQ(1,8)*d(h,h)**2
    raw=inte(kinetic-potential)
    out=raw
    for l in L:
        for k in [0,2,4,6]:
            z=P(l)*C(k)
            vz=z.diff(y)
            T=sum((W1(n,z,v)+W1(n,h,vz))*u[n] for n in u)-QQ(1,2)*sum(K1(i,j,z)*u[i]*u[j] for i in u for j in u)+err1[l]*C(k).diff(y)/l[0]
            V=4*h*h*z-2*z*d(h,h)-4*h*d(h,z)
            grad=inte(8*(1-y*y)*T-V)
            n=l[0]
            diag=S.Rational(mass(l))*Q(8*k*k-n*(n-1)*(n+2),n*(2 if k else 1))
            out-=grad**2/(2*diag)
    return raw,out
