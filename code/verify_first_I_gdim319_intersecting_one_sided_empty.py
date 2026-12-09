#!/usr/bin/env python3
"""Two intersecting opposite one-sided parents force the original principal Pfaffian to vanish."""
import json
import resource
import signal
from functools import cache,reduce
from math import prod

from flint import fmpq_mpoly,fmpq_mpoly_ctx
from first_I_ex311_ordinary_joint import (
    A,C,DATA,O,R,TWELVE,Z,a,c,d,incidence,j,k,normalize,original,strip,u,x,y,
)

PIVOTS=((5,0),(18,4),(0,1),(12,3),(25,5),(13,2),(4,6),(2,9),(1,7),(8,10),(17,8))
UNITS=(u,u-1,u+1,A,k,j,k-1,k+1,j-1,j+1,d)
MOD=k*k+1


def system():
    rows=[r+[Z] for r in incidence((0,u,-1,0),(A,0,C,1),k)+incidence((0,1,-u,0),(A,0,c,1),j)]
    rows[12][-1]=O;rows[25][-1]=d
    active={i:strip(row,UNITS) for i,row in enumerate(rows)};used=[]
    for i,col in PIVOTS:
        row=active.pop(i);q=row[col]
        assert normalize(q,UNITS)==O
        used.append((col,row))
        for m,v in active.items():
            if v[col]:active[m]=strip([q*y-v[col]*z for y,z in zip(v,row)],UNITS)
    vals={11:a,12:O}
    for col,row in reversed(used):
        n=-sum((row[i]*v for i,v in vals.items()),Z);g=n.gcd(row[col]);den=row[col]/g
        vals={i:v*den for i,v in vals.items()};vals[col]=n/g
    theta=strip([vals[i]for i in range(13)],UNITS)
    assert normalize(theta[-1],UNITS)==O
    return {i:normalize(rr[11]*a+rr[-1],UNITS) for i,rr in active.items() if any(rr)},theta[:12]


def conjugate(q):
    return q.compose(x,y,u,A,C,-k,a,c,j,d)%MOD


def substitute(polys,images):
    maxima=[max(q.degrees()[i] for q in polys)for i in range(10)]
    return [sum((v*prod(n**t*dd**(e-t)for t,e,(n,dd) in zip(m,maxima,images))
                 for m,v in q.to_dict().items()),Z)%MOD for q in polys]


def fraction(n,den):
    n=(n*conjugate(den))%MOD;den=(den*conjugate(den))%MOD
    g=n.gcd(den);n,den=n/g,den/g
    assert normalize(den,(u,u-1,u+1,A,d))==O
    return n,den


def same_zeros(f,g):
    # The norm is taken only on the quotient after dividing over Q(k).
    # Multiplication by the conjugate of the denominator clears Gaussian coefficients.
    a=(f*conjugate(g))%MOD;b=(g*conjugate(g))%MOD
    out,rem=divmod(a,b)
    assert not rem and out
    n=(out*conjugate(out))%MOD
    assert normalize(n,(u,u-1,u+1,A,d))==O


def verify():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    rows,theta=system()
    src=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'))
    data=json.loads(DATA.with_name('scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text())
    q=fmpq_mpoly(data['records'][4]['quadric'],src)
    deg=q.degrees()[-1]
    Q=sum((v*prod(z**n for n,z in zip(m[:12],theta))*x**m[12]*y**m[13]*
           (1+u*u)**m[14]*u**(deg-m[14]) for m,v in q.to_dict().items()),Z)
    axes=(0,1,4,7);gauss=[(g,O) for g in R.gens()];gauss[8]=(-k,O)
    row0,row1=substitute([rows[10],rows[23]],gauss)
    cg=fraction(-(row1-c*row1.derivative(7)),row1.derivative(7))
    # Here the new x coordinate is x_old − A*u*y, so x_old = x + A*u*y.
    names=list(gauss);names[7]=cg;names[0]=(x+A*u*y,O)
    eq=substitute([row0],names)[0];yg=fraction(-(eq-y*eq.derivative(1)),eq.derivative(1))
    names[1]=yg;names[0]=fraction(x*yg[1]+A*u*yg[0],yg[1])
    assert not any(substitute([rows[i] for i in (6,10,15,19,23)],names))
    s=u*u;L=u*A**3;U=s*(A*C+1)+L
    V=u*A*x-1+s*L
    Q1=substitute([Q],names)[0]
    same_zeros(Q1,(d+k)*(k*V+(s-1)*d*U))
    pnum,pden=1-s*L+k*(s-1)*d*U,u*A
    graphP=[(z,O)for z in R.gens()];graphP[0]=(pnum,pden)
    row14=substitute([rows[14]],names)[0]
    same_zeros(substitute([row14],graphP)[0],U**2)
    # U=V=0. The two pivot rows recover x,y,c uniquely.
    end=list(gauss)
    end[0]=(s+u*A**3+1,u*A);end[1]=(s*A**3+u+A**3,u*A*A)
    end[4]=(-u-A**3,u*A);end[7]=(-u*A**3-1,A)
    assert not any(substitute([rows[i]for i in (10,23)],end))
    assert not substitute([u*A*(x-A*u*y)-1+s*L,U],end)[0]
    assert not substitute([U],end)[0]
    actual=strip(substitute(theta,end),(u,u-1,u+1,A,d))
    _,kernel=original();sub=[(ix,row) for ix,row in zip(TWELVE,kernel) if ix[1]<6]
    cc=substitute([q for ix,row in sub for q in row],end)
    mat={ix:sum((v*z for v,z in zip(cc[12*i:12*i+12],actual)),Z)%MOD for i,(ix,row) in enumerate(sub)}
    @cache
    def pf(indices):
        if not indices:return O
        return sum(((-1)**(i+1)*mat[indices[0],indices[i]]*pf(indices[1:i]+indices[i+1:])
                    for i in range(1,len(indices))),Z)%MOD
    assert not pf(tuple(range(6)))
    signal.alarm(0)
    print('PASS intersecting one-sided parents: five affine rows, native Q10, square obstruction and vanishing principal Pfaffian over Q(i)')


if __name__=='__main__':
    verify()
