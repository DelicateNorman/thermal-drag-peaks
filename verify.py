"""Ball enclosures for the bifurcation data and a finite two-peak example."""
from flint import arb as R,ctx
ctx.prec=196

def need(ok,name):
    if not ok:raise ArithmeticError(name)

def data(z):
    e=(-z).exp()
    n=e/(1-e)
    L=-(1-e).log()
    P=e.polylog(2)
    v=z*(1+n)
    p=z*n
    fp=L-p
    fpp=n*(v-2)
    a=-z*fpp/fp
    B=1-v+v*(1-p)/(v-2)
    jp=5*z*z*L-z**3*n-4*z*P
    jpp=14*z*L-8*z*z*n+z**3*n*(1+n)-4*P
    A=-z*(jpp*fp-jp*fpp)/(fp*fp)
    return a,B,A,fp

def match(z):
    a,B,_,_=data(z)
    left,right=R(3),R(4)
    need(data(left)[0]<a and a<data(right)[0],"matching bracket")
    for i in range(116):
        y=(left+right)/2
        q=data(y)[0]
        if q<a:left=y
        elif q>a:right=y
        else:raise ArithmeticError("matching sign")
    interval=(left+right)/2+R(0,(right-left)/2)
    return interval,B-data(interval)[1]

def constants(low="0.39969289401845757073609",high="0.39969289401845757073610",show=False):
    left,right=R(low),R(high)
    need(left>0 and left<right and right<R(2).log(),"root interval")
    y0,d0=match(left)
    y1,d1=match(right)
    need(d0<0 and d1>0,"tangency signs")
    u=left.union(right)
    v=y0.union(y1)
    r=v/u
    a,B,A,g=data(u)
    b,D,E,h=data(v)
    C=r*(A-E/r**2)/(b*(b+D))
    w=-g/(r*h)
    for t,d in [(r,8558667117752),(C,8401200644801),(w,421110167102)]:
        need(t*10**12>d and t*10**12<d+1,"constant bracket")
    if show:
        for name,t in [('u',u),('v',v),('ratio',r),('correction',C),('weight',w)]:
            print(name,t.str(16))

def slopes():
    need(R(2).log()>R('.69') and R(2).log()<R('.70'),"log two")
    for v,p in [('2','.41'),('2.5','.27'),('3','.20')]:
        z=R(v)-R(p)
        need(z/(1-(-z).exp())<R(v),"high branch parameter")
    need(R('1.4')*(R('.31')+2*(R('.31')/R('.6'))**2+R('.4')/R('.6'))<R('2.12'),
         "low slope")
    for l,p,m in [('2','.41','.5'),('2.5','.27','1'),('3','.20','2')]:
        p=R(p)
        h=R(m)
        need(4*(1-p)**2>p*h,"decreasing bound")
        need(R(l)*(1-2*p+2*((1-p)/h)**2-p/h)>R('2.36'),"high slope")
    need(4*(R('.6')-R('.2')**2/(8*R('.8')**2))>R('2.36'),"final range")
    print("slope inequalities verified")

def response(z,x):
    q=z/(1-(z/x)**2)
    e=(-z).exp()
    E=(-x*x/z).exp()
    L=-(1-e).log()-(1-E).log()
    return q*L-2*(q/x)**2*(e.polylog(2)-E.polylog(2))

def example(x=5,r=16,w=1,show=False):
    values=[]
    for t in ['.02','.05','.30','.65','1']:
        z=R(t)
        need(0<z and z<x,"physical range")
        values.append(response(z,x)+w*response(r*z,r*x))
    need(values[0]<values[1] and values[1]>values[2] and
         values[2]<values[3] and values[3]>values[4],"two peaks")
    if show:
        for t,n in zip(values,[492,627,439,466,442]):
            need(1000*t>n and 1000*t<n+1,"sample interval")
            print("sample",t.str(14))

if __name__=='__main__':
    for i in range(-1,6):
        z=R(2).log()/R(32)**(R(i)/2)
        need(0<z and z<5,"three-line argument")
        val=sum(response(z*32**j,5*32**j) for j in range(3))
        need(val<R('.37') if i%2 else val>R('.46'),"three-line test")
    print("seven three-line comparisons verified")
    slopes()
    constants(show=True)
    example(show=True)
    for changes in [dict(x=2),dict(r=4),dict(w=0),dict(w=50)]:
        try:example(**changes)
        except ArithmeticError as exc:print('rejected',changes,str(exc))
        else:raise RuntimeError("negative control passed")
    try:constants(high='0.399692894018457570736091')
    except ArithmeticError as exc:print('rejected shifted bracket',str(exc))
    else:raise RuntimeError("negative control passed")
