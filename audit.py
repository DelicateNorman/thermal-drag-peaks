"""Numerical checks by exponential series, integration and differentiation."""
import mpmath as m
from boxes import rows,jets

def need(ok):
    if not ok:raise ArithmeticError("numerical comparison")

def series(z,N):
    power=m.exp(-z)
    e=power
    g,d,h,p,q=[m.mpf(0)]*5
    for k in range(1,N+1):
        kz=k*z
        g+=e*(1-kz)/k
        d+=e*(kz-2)
        h+=e*k*(3-kz)
        p+=e*z*(5*kz-kz*kz-4)/(k*k)
        q+=e*(14*kz-8*kz*kz+kz**3-4)/(k*k)
        e*=power
    return -z*d/g,1+z*h/d,-z*(q*g-p*d)/(g*g),-d/g-z*(h*g-d*d)/(g*g)

def constants(N):
    def match(u,v):
        a,b,_,_=series(u,N)
        c,d,_,_=series(v,N)
        return a-c,b-d
    u,v=m.findroot(match,(.40,3.42))
    r=v/u
    c=r*(series(u,N)[2]-series(v,N)[2]/r**2)/(v*series(v,N)[3])
    print("series length",N,"ratio",m.nstr(r,30),"correction",m.nstr(c,30))
    return r,c

def direct(z,x):
    # Equation (1), with the logarithm of the Doppler factor as variable.
    eta=m.log(x/z)
    C=m.cosh(eta)
    def density(t):
        y=m.exp(t)
        return (C-y)*y/m.expm1(x*y)
    return x*x*m.quad(density,[-eta,0,eta])/(2*m.sinh(eta)**2)

def response(z,x):
    y=x*x/z
    q=z/(1-z/y)
    return (q*(L(z)+L(y))-2*(q/x)**2*(P(z)-P(y)))

L=lambda s:-m.log1p(-m.exp(-s))
P=lambda s:m.polylog(2,m.exp(-s))
p=lambda s:s/m.expm1(s)

def test_rows(z,y):
    x=m.sqrt(z*y)
    u=z/y
    got=rows(u,L(z),u*L(z),L(y),(P(z)-P(y))/y,*jets(p(z),z),*jets(p(y),y))
    a,b,c,d,e=list(m.diffs(lambda s:response(s,x),z,4))
    ref=[b,z*c,z*c+z*z*d,z*c+3*z*z*d+z**3*e]
    for k,(g,h) in enumerate(zip(got,ref)):
        need(abs(g-(1-u)**(3+k)*h)<m.mpf("1e-42"))

if __name__=="__main__":
    m.mp.dps=54
    r,c=constants(400)
    m.mp.dps=76
    R,C=constants(600)
    need(abs(r-R)+abs(c-C)<m.mpf("1e-48"))
    m.mp.dps=54
    for t,j in zip(['.02','.05','.30','.65','1'],[492,627,439,466,442]):
        z=m.mpf(t)
        s=direct(z,5)+direct(16*z,80)
        need(j<1000*s<j+1)
    print("five two-line values checked by integration")
    for i in range(-1,6):
        z=m.log(2)/m.sqrt(32)**i
        s=sum(direct(z*32**j,5*32**j) for j in range(3))
        need(s<m.mpf('.37') if i%2 else s>m.mpf('.46'))
    print("seven three-line values checked by integration")
    for y in [.001,.1,1,2,5,16,64,100,256,400]:
        for u in [.00001,.001,.02,.0625]:
            test_rows(m.mpf(y)*m.mpf(u),m.mpf(y))
    print("160 derivative entries checked within 1e-42")
