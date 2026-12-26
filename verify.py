"""Exact action calculation and branch checks."""
from action import S,Q,quartic,a,b,mass
import copy,json
from pathlib import Path
from math import isqrt
from functools import cache

def need(flag):
    if not flag:raise ValueError("invalid certificate")

r=S.symbols("r")

@cache
def calculate():
    obs=[(j,*quartic(1,j)) for j in [-2,-1,0,1,2]]
    raw,corrected=[S.Poly(S.interpolate([(row[0],row[k]) for row in obs],r),r) for k in [1,2]]
    need(quartic(0,1)==(raw.nth(4),corrected.nth(4)))
    return raw,corrected

def read_intervals(pairs,unit):
    need(type(pairs) is list and len(pairs)==3)
    for v in pairs:
        need(type(v) is list and len(v)==2 and all(type(q) is int for q in v))
        need(v[0]+1==v[1])
    return [(Q(i,unit),Q(j,unit)) for i,j in pairs]

def check(data,display=False):
    need(type(data) is dict and set(data)=={"quartic","shape_intervals","detuning_intervals"})
    raw,poly=calculate()
    need(data['quartic']==[str(poly.nth(k)) for k in range(5)])
    A=S.Rational(mass(a))/4
    B=9*S.Rational(mass(b))/8
    need(A==Q(1,15) and B==Q(2,5))
    da=(4*poly.as_expr()-r*poly.diff().as_expr())/A
    db=poly.diff().as_expr()/B
    D=S.Poly(-da,r)
    P=S.Poly(db-r*da,r)
    need(D.degree()==2 and P.degree()==3)
    if display:
        print("Raw",raw.as_expr())
        print("Reduced",poly.as_expr())
        print("Shape equation",P.primitive()[1].as_expr())
        print("Squared-frequency shift",D.as_expr())
    shapes=read_intervals(data["shape_intervals"],1000)
    shifts=read_intervals(data["detuning_intervals"],10)
    need(shapes[0][1]<0<shapes[1][0]<shapes[1][1]<shapes[2][0])
    need(shapes[1][1]<-shapes[0][1])
    for (lo,hi),(x,y) in zip(shapes,shifts):
        need(P.eval(lo)*P.eval(hi)<0)
        need(D.diff().eval(lo)*D.diff().eval(hi)>0)
        need(x<D.eval(lo)<y<0 and x<D.eval(hi)<y)
        if display:
            for _ in range(55):
                mid=(lo+hi)/2
                if P.eval(mid)*P.eval(lo)<0:hi=mid
                else:lo=mid
            print('Root and shift',format(float(mid),'.12f'),format(float(D.eval(mid)),'.12f'))
    return True

def controls(data):
    count=0
    for i in range(5):
        mod=copy.deepcopy(data)
        mod["quartic"][i]="1"
        try:check(mod)
        except ValueError:count+=1
        else:raise ArithmeticError("accepted altered coefficient")
    for key in ["shape_intervals","detuning_intervals"]:
        for i in range(3):
            for j in [-1,1]:
                mod=copy.deepcopy(data)
                mod[key][i]=[k+j for k in mod[key][i]]
                try:check(mod)
                except ValueError:count+=1
                else:raise ArithmeticError("accepted altered interval")
    print("Invalid certificates rejected",count)

if __name__=="__main__":
    data=json.loads(Path("coefficients.json").read_text())
    check(data,True)
    controls(data)
    resonances=[]
    for l in range(2,257,2):
        weight=l*(l-1)*(l+2)
        k=isqrt(weight//8)
        if weight==8*k*k:resonances.append((l,k))
    need(resonances==[(2,1),(4,3)])
    print("Resonant degree-frequency pairs through degree 256",resonances)
