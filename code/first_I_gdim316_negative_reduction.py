"""Exact coefficient changes for a negative first parent and an ordinary second parent."""
import itertools
import json
from functools import cache
from math import prod

from flint import fmpq_mpoly,fmpq_mpoly_ctx

import first_I_gdim310_mixed_incidence as native
from first_I_gdim315_negative_joint import negative_chart
from verify_first_I_gdim311_mixed_zero_ratio import original_quadric

h,p,u,A,C,j=native.B.gens()
one,zero=native.O,native.Z
s0=u*u
gate=h**3*s0*s0+h*h*p*s0+1
params=[(1-h*h*p,h),(h-p,one),(s0+1,u)]
invariant_ring=fmpq_mpoly_ctx.get(('s','r','j','T','X','Y','Z','w'))
s,r,J,T,X,Y,Z,w=invariant_ring.gens()
ONE=invariant_ring.constant(1);ZERO=invariant_ring.constant(0)


def monic(f,units=()):
    if not f:
        return f
    for g in units:
        while not f%g:
            f=f/g
    return f/f.leading_coefficient()


def substitute(f,images,zero):
    if not f:
        return zero
    degrees=f.degrees()
    return sum((q*prod(n**i*d**(m-i) for i,m,(n,d) in zip(e,degrees,images))
                for e,q in f.to_dict().items()),zero)


def physical_pairings(phase,lift):
    """Compute the two unrescaled pairings on the same (a,c) axes, in the same word frame."""
    entries=json.loads(native.first.DATA.read_text())['global_kernel_numerator']
    co=native.transform([fmpq_mpoly(q,native.first.ORIGINAL)for row in entries for q in row],params)
    cells=[sum(lift(q)*a for q,a in zip(co[i:i+12],phase)) for i in range(0,len(co),12)]
    fw=native.transform(sum(native.first.frame(),[]),params[:2]+[(u,one),(one,one),(one,one)])
    frame=[fw[i:i+12] for i in range(0,len(fw),12)]
    def pairing(mark):
        va,vc=([sum((mark[i]*frame[4*i+axis][k] for i in range(4)),zero)
                for k in range(12)]for axis in (0,2))
        return sum(g*lift((va[i]*vc[t]-va[t]*vc[i])*(int(t<6)-int(i>=6)))
                   for (i,t),g in zip(native.first.TWELVE,cells))
    return [pairing(mark) for mark in [(zero,u,-one,zero),(zero,one,-u,zero)]]


@cache
def ordinary():
    images=[(z,one) for z in native.B.gens()]
    units=native.BASE+(gate,A,A-h*u,j,j-1,j+1)
    S,lift,phase,rows,beta=negative_chart(images,units)
    t0,t1,d=S.gens()[-3:]
    a,b=physical_pairings(phase,lift)
    assert a and b
    assert lift(u*A)*b*d==-a*(lift(h*s0)*d+lift(2*(s0-1))*t0)
    b=monic(beta,list(map(lift,units)))
    q10=monic(original_quadric(10,phase,lift,params),list(map(lift,units)))
    return S,lift,phase,rows,monic(q10/b,list(map(lift,units))),list(map(lift,units))


def scale(f):
    """Set A=h u r, C=Z/(h u), p=Y/h², d=1, t0=h s(T−1)/(2(s−1)), t1=w."""
    terms=[]
    for (i,k,n,a,c,jj,e,b,d),v in f.to_dict().items():
        terms.append((i-2*k+a-c+e,n+a-c+2*e,k,a,c,jj,e,b,v))
    low_h=min(row[0] for row in terms);low_u=min(row[1] for row in terms)
    deg=max(row[6] for row in terms)
    assert all((i-low_h)%3==(n-low_u)%2==0 for i,n,*rest in terms)
    f=sum((v*X**((i-low_h)//3)*s**((n-low_u)//2)*Y**k*r**a*Z**c*
            J**jj*(T-1)**e*(2*(s-1))**(deg-e)*w**b
            for i,n,k,a,c,jj,e,b,v in terms),ZERO)
    return monic(f,(X,s,s-1,r,r-1,J,J-1,J+1,T,X*s*s+Y*s+1))


@cache
def linear_forms():
    _,_,_,rows,Q,units=ordinary()
    return [scale(monic(f,units)) for f in [rows[2],rows[6],rows[10],Q]]


def three_det(matrix,cols):
    out=ZERO
    for perm in itertools.permutations(range(3)):
        inversions=sum(x>y for i,x in enumerate(perm) for y in perm[i+1:])
        out+=(-1)**inversions*prod(matrix[i][cols[z]] for i,z in enumerate(perm))
    return out
