"""Interval checks on a single Planck line in two scaled variables."""
from flint import arb as R,ctx
from functools import lru_cache
from collections import Counter
ctx.prec=128
U=1/16
bnd=45/64
slope=3.5
counts=Counter()
def need(ok,why):
    if not ok:raise ArithmeticError(why)
def box(a,b):
    return R(a).union(R(b))
@lru_cache(None)
def point(t,inv):
    if t==0:
        if inv:return (R(0),)*3
        return R(0),R.pi()**2/6,R(1)
    y=1/R(t) if inv else R(t)
    e=(-y).exp()
    return -(1-e).log(),e.polylog(2),y*e/(1-e)
def jets(p,z):
    v=z+p
    a=1-v
    b=v*(1-p)
    return p,p*a,p*(a*a-b),p*(a**3-3*a*b-b*(1-p)+v*p*a)
@lru_cache(None)
def section(a,b,inv):
    t=box(a,b)
    if inv and b<=1/64:
        tiny=R(0,1e-15)
        return tiny,tiny,*([tiny]*4)
    if inv:
        need(a>0,"far cut")
    L,P,p=(x.union(y) for x,y in zip(point(a,inv),point(b,inv)))
    if a==0:
        need(not inv and b<1/8,"origin cut")
        L=R(0,2*R(b)*(2/R(b)).log())
    return L,P,*jets(p,1/t if inv else t)

@lru_cache(None)
def regular(t):
    if t==0:return R(0),R(0),R(1)
    L,P,p=point(t,False)
    logt=R(t).log()
    return L+logt,logt-1-(P-R.pi()**2/6)/t,p
@lru_cache(None)
def warm(a,b):
    L,G,p=(x.union(y) for x,y in zip(regular(a),regular(b)))
    return L,G,*jets(p,box(a,b))

def rows(u,Z,V,Y,W,p,i,j,k,q,l,m,n):
    v=1-u
    f=-4*(u+1)*W+v*((3*u+1)*Z+(u+3)*Y)+v*v*(q-p)
    H=(-4*(3*u*u+8*u+1)*W+2*v*((5*u+7)*V+(u*u+9*u+2)*Y)
       +v**2*(-(5*u+1)*p+3*(u+1)*q)-v**3*(i+l))
    dH=(-4*(9*u**3+55*u*u+31*u+1)*W
       +v*(32*(u*u+4*u+1)*V+4*(u+1)*(u*u+22*u+1)*Y)
       +4*v**2*(-u*(5*u+7)*p+(2*u*u+9*u+1)*q)
       -v**3*((7*u+1)*i+(5*u+3)*l)+v**4*(m-j))
    ddH=(-4*(27*u**4+338*u**3+492*u*u+102*u+1)*W
        +4*v*((25*u**3+231*u*u+207*u+17)*V+(2*u**4+107*u**3+285*u*u+85*u+1)*Y)
        +4*v**2*(-2*u*(9*u*u+40*u+11)*p+(5*u**3+67*u*u+47*u+1)*q)
        -2*v**3*(u*(17*u+23)*i+(9*u*u+29*u+2)*l)
        +v**4*((7*u+3)*m-(9*u+1)*j)-v**5*(k+n))
    return f,H,dH,ddH

def middle(a,b,c,d,kind):
    if kind in ("warm","edge"):
        u=box(a,b)
        need(R(a)*c==R(a*c) and R(b)*d==R(b*d),"dyadic products")
        Z,P,p,i,j,k=warm(a*c,b*d)
        Y,Q,q,l,m,n=warm(c,d)
        if a==0:
            ulog=R(0,-R(b)*R(b).log())
        else:
            ulog=u*u.log()
        V=u*Z-ulog
        W=ulog+1-u-u*P+Q
        if kind=="edge":
            Z-=u.log()
            kind="side"
        else:
            kind="low"
    else:
        z=box(a,b)
        w=box(c,d)
        if R(a)*c>U:return True
        u=(w*z).intersection(R(U/2,U/2))
        Z,P,p,i,j,k=section(a,b,False)
        Y,Q,q,l,m,n=section(c,d,True)
        W=w*(P-Q)
        V=Z*w if a==0 else u*Z
    v=1-u
    f,H,dH,ddH=rows(u,Z,V,Y,W,p,i,j,k,q,l,m,n)
    if kind in ("side","top"):return f<0
    if kind=="mid":return H<0
    if kind=="high":
        if H<0:return True
        if not (H>0 or dH>0):return False
    test=H*(ddH+slope*v*v*H)-dH*dH
    if kind=="low":return H<0 and test>0
    return test<0

def walk(a,b,c,d,kind,depth=0):
    if kind not in ("warm","edge"):
        if R(a)*c>U or (kind=="side" and R(b)*d<U):return
    if (a>0 or b<.125) and middle(a,b,c,d,kind):
        counts[kind]+=1
        return
    need(depth<50,repr((a,b,c,d,kind)))
    if (b-a)/max(a,.05)>(d-c)/max(c,.015625):
        h=(a+b)/2
        walk(a,h,c,d,kind,depth+1)
        walk(h,b,c,d,kind,depth+1)
    else:
        h=(c+d)/2
        walk(a,b,c,h,kind,depth+1)
        walk(a,b,h,d,kind,depth+1)

if __name__=='__main__':
    walk(0,U,0,1,"warm")
    walk(U,U,0,1,"edge")
    for c,d in [(1/2,1),(1/4,1/2),(1/8,1/4),(1/16,1/8),(1/32,1/16),(1/64,1/32),(0,1/64)]:
        walk(U,bnd,c,d,"side")
        walk(0,bnd,c,d,"low")
        walk(bnd,1.375,c,d,"mid")
        walk(1.375,16,c,d,"high")
        walk(bnd,bnd,c,d,"top")
    print("verified cells",sorted(counts.items()),"total",sum(counts.values()))
    # Incorrect curvature margins at two interior points must fail.
    for z,w,kind,bad in [(0.5,1/16,"low",0.1),(4,1/128,"high",8)]:
        need(middle(z,z,w,w,kind),"true comparison")
        slope=bad
        need(not middle(z,z,w,w,kind),"wrong curvature accepted")
        print("rejected",kind,bad)
        slope=3.5
