"""Verify all row identities and elementary tail constants."""
import sympy as s
from boxes import rows,jets

def need(ok,name):
    if not ok:raise ArithmeticError(name)

u,y,z,Z,Y,W,p,q,t=s.symbols("u y z Z Y W p q t")
def deriv(h):
    return (2*u*h.diff(u)+z*h.diff(z)-y*h.diff(y)
            +p*(1-z-p)*h.diff(p)-q*(1-y-q)*h.diff(q)
            -p*h.diff(Z)+q*h.diff(Y)+(W-u*Z-Y)*h.diff(W))
v=1-u
G=(Z+Y)/v-2*W/v**2
f=s.factor(G+deriv(G))
values=rows(u,Z,u*Z,Y,W,*jets(p,z),*jets(q,y))
for i,value in enumerate(values):
    need(s.cancel(value-v**(3+i)*f)==0,"row identity")
    need(s.expand(value.subs({Z:Z-t,Y:Y-t,W:W-v*t})-value)==0,"log cancellation")
    if i<3:f=s.factor(deriv(f))
print("four derivative rows and log cancellations checked")

S=1/(1-u)
T=2*u*S**2/16
bounds=[]
for j in range(5):
    bounds.append((S+T).subs(u,s.Rational(1,16)))
    S=s.factor(2*u*S.diff(u))
    T=s.factor(2*u*T.diff(u)-T)
for j,cap in enumerate([2,1,1,2,5]):
    val=bounds[j]+sum(s.binomial(j,k)*bounds[k] for k in range(j+1))/50
    need(val<cap,"large-z bound")
need(1-s.Rational(1,50)-s.Rational(51,50)*s.Rational(2,16**2)*(s.Rational(16,15))**2>s.Rational(9,10),"lower")
print("large-z geometric moments checked")
