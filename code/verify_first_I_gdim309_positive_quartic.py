#!/usr/bin/env python3
"""Identify the entire simple-root positive-positive candidate scheme with the quartic conic cover on its physical open."""
import itertools
import resource
import signal

from verify_first_I_gdim308_positive_plane import BASE,S,ONE,Z,a,b,c,d,data,h,p,strip,u


def coefficients(f,idx):
    groups={}
    for m,val in f.to_dict().items():
        degree=m[idx]; ex=list(m); ex[idx]=0
        groups.setdefault(degree,{})[tuple(ex)]=val
    return {i:S.from_dict(v) for i,v in groups.items()}


def quartic():
    L,K,pf,(Q0,Q1,Q2)=data(); lb=L.derivative(4); lc=L-lb*b
    def plane(g):
        if not g:
            return g
        co=coefficients(g,4); top=max(co)
        return strip(sum((q*(-lc)**i*lb**(top-i) for i,q in co.items()),Z))
    conic=plane(Q0); other=plane(Q2)
    f2=conic.derivative(5).derivative(5)/2
    assert strip(f2)==ONE
    linear=f2*other-other.derivative(5).derivative(5)*conic/2
    X=linear.derivative(5); Y=linear-X*c
    assert X.degrees()[5]<=0 and Y.degrees()[5]<=0
    A=(conic-f2*c*c).derivative(5); C=conic-f2*c*c-A*c
    norm=f2*Y**2-A*X*Y+C*X**2
    simple=h**3+h*h*p+1
    binary=strip(norm/simple**2)
    assert h*(3*h*h-2*(h-p)*h)+1-h*h*p==simple
    assert {m[3:] for m in binary.to_dict()}=={(i,0,0,4-i) for i in range(5)}
    roots={(i,4-i):S.from_dict({m[:3]+(0,0,0,0):v for m,v in binary.to_dict().items() if m[3]==i}) for i in range(5)}
    upper=h**3*u**4+h*h*p*u*u+1
    assert strip(roots[4,0])==upper**2
    def at_upper(f):
        co=coefficients(f,1); top=max(co)
        return strip(sum((q*(-h**3*u**4-1)**i*(h*h*u*u)**(top-i) for i,q in co.items()),Z))
    assert at_upper(roots[3,1])==(h**3*u**4-1)**2
    q2=at_upper(roots[2,2]); cleared=max(4*(m[0]//3) for m in q2.to_dict())
    reductions=[sum((v*u**(m[2]+cleared-4*(m[0]//3)) for m,v in q2.to_dict().items() if m[0]%3==i),Z) for i in range(3)]
    assert [strip(v) for v in reductions]==[ONE,Z,Z]
    def reduce_c(f):
        for n in range(f.degrees()[5],1,-1):
            coeff=coefficients(f,5).get(n,Z)
            f=f2*f-c**(n-2)*coeff*conic
        return f
    conj=f2*Y-A*X-f2*X*c
    assert not reduce_c(conj*linear-norm)%conic
    for i,j in itertools.combinations(range(6,12),2):
        eq=plane(pf(tuple(range(6))+(i,j)))
        remainder=reduce_c(conj*reduce_c(eq))
        assert not remainder%binary
        assert len(remainder)<=100000 and max(remainder.degrees(),default=0)<=100
    return conic,other,binary,plane(pf(tuple(range(6)))),plane(K)


def verify():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    quartic();signal.alarm(0)
    print('PASS simple marked root: finite flat degree four, two plane conics imply every original bordered Pfaffian, both projection boundary cases included')


if __name__=='__main__':
    verify()
