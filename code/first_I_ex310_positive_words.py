"""Adapted word pairings for the positive-positive quartic in the original twelve phases."""
import json
from functools import cache, reduce
from itertools import product

from flint import fmpq_mpoly
import verify_first_I_gdim306_positive_moving_parent as first
import verify_first_I_gdim307_positive_distinct_roots_empty as joint
import verify_first_I_gdim308_positive_plane as plane

S=plane.S
h,p,u,a,b,c,d=S.gens()
zero=S.constant(0)


def add(x,y):
    return x[0]+y[0],x[1]+y[1]


def mul(x,y):
    return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]


def wedge(A,B,C,D):
    x,y=mul(A,D),mul(B,C)
    return x[0]-y[0],x[1]-y[1]


def common(polys):
    return reduce(lambda x,y:x.gcd(y),(v for v in polys if v))


def word_data():
    L,K,pf,(q0,_,q2)=plane.data()
    lb=L.derivative(4); lc=L-lb*b
    def project(pol,degree):
        out=zero
        for k in range(degree+1):
            coef=S.from_dict({(*m[:4],0,*m[5:]):v for m,v in pol.to_dict().items() if m[4]==k})
            out+=coef*(-lc)**k*lb**(degree-k)
        assert not pol or pol.degrees()[4]<=degree
        return out

    first_frame,_,params=joint.joint(False)
    phases=[sum((plane.lift(coeff)*x for coeff,x in zip(row,(a,b,c,d))),zero) for row in first_frame]
    kernel=json.loads(first.DATA.read_text())['global_kernel_numerator']
    raw=joint.substitute([fmpq_mpoly(x,first.ORIGINAL) for row in kernel for x in row],params)
    matrix={key:sum((plane.lift(co)*v for co,v in zip(raw[12*j:12*j+12],phases)),zero)
            for j,key in enumerate(first.TWELVE)}
    frame=[]
    for row in first.frame():
        frame.append([sum((v*h**(1-m[0])*(1-h*h*p)**m[0]*(h-p)**m[1]*u**m[2]
                           for m,v in poly.to_dict().items()),zero) for poly in row])
    basis=((0,u,-1,0),(h,0,h*p,u),(0,1,-u,0),(u*h,0,u*h*p,1))
    @cache
    def word(i,j):
        return [sum((x*y*frame[4*r+s][k] for r,x in enumerate(basis[i]) for s,y in enumerate(basis[j]) if x and y),zero)
                for k in range(12)]
    gram={}
    for i,j,k,l in product(range(4),repeat=4):
        left,right=word(i,j),word(k,l)
        re,im=zero,zero
        for (r,s),coeff in matrix.items():
            det=coeff*(left[r]*right[s]-left[s]*right[r])
            if r<6<=s:
                im+=det
            else:
                re+=det*(1 if s<6 else -1)
        gram[i,j,k,l]=project(re,1),project(im,1)
    content=common(v for pair in gram.values() for v in pair)
    assert plane.strip(content).is_constant()
    gram={key:tuple(v/content for v in pair) for key,pair in gram.items()}
    B2=h*d+2*(u*u-1)*a
    def support(pair, polynomial):
        if all(pair):
            quotient,rem=divmod(pair[0],pair[1])
            assert not rem and quotient.is_constant()
        return all(not z or plane.strip(z)==plane.strip(polynomial) for z in pair) and any(pair)
    assert support(gram[0,2,0,3],d) and support(gram[2,0,2,1],B2) and support(gram[0,1,2,3],K)
    assert support(gram[0,3,2,1],K) and support(gram[0,2,3,1],K) and not any(gram[0,2,2,1])
    for i,j,k,l in product(range(4),repeat=4):
        re,im=gram[i,j,k,l]
        assert (re,-im)==gram[j,i,l,k]
    rows=[[gram[0,j,i,1] for j in (1,2,3)] for i in (2,3)]
    f,g=rows
    xx=[wedge(f[j],f[k],g[j],g[k]) for j,k in ((1,2),(2,0),(0,1))]
    content=common(v for pair in xx for v in pair)
    assert plane.strip(content).is_constant()
    xx=[(zero,zero)]+[tuple(v/content for v in pair) for pair in xx]
    assert support(xx[1],K**2) and support(xx[3],K*B2*(h**3+h*h*p+1))
    phi={}
    for i,j in product(range(4),repeat=2):
        value=reduce(add,(mul(gram[0,m,i,j],v) for m,v in enumerate(xx)),(zero,zero))
        dual=reduce(add,(mul(gram[0,j,i,m],(v[0],-v[1])) for m,v in enumerate(xx)),(zero,zero))
        assert dual==(value[1],value[0])
        phi[i,j]=value
    P=plane.strip(project(pf(tuple(range(6))),3))
    assert not P%K
    return (plane.strip(project(q0,2)),plane.strip(project(q2,2)),P,K,B2),xx,phi
