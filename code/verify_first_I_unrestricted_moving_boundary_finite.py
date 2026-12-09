#!/usr/bin/env python3
"""Exclude affine phase lines at the moving projective boundary of the fifteen quadrics."""
from collections import defaultdict
import math
import resource
import signal

from flint import fmpq_mpoly_ctx
from verify_first_I_gdim280_unrestricted_parent import COLUMNS, source_matrix

R=fmpq_mpoly_ctx.get(('s','r','t','k'))
S,U,T,K=R.gens()
ZERO=R.constant(0)
ONE=R.constant(1)
UNITS=(S,S-1,S+1,U,U-1,T,T-1,T+1,T*T+1,T*T+T+1,K-1,K+1,K*K+2*K-1,
       U*T-1,S*T-U)
V=(2*T*(T*S+1),2*T*T*(1-S*S),-2*T**3*S-3*T*T*S-T-2,ZERO)


def strip(rows):
    common=rows[0]
    for f in rows[1:]:
        common=common.gcd(f)
    result=list(rows)
    for g in UNITS:
        while common and not common%g:
            common//=g
            result=[f//g for f in result]
    scale=next((f.leading_coefficient() for f in result if f),1)
    return [f/scale for f in result]


def transform(row):
    # Simultaneously clear powers of u and t before using u^2=s and uA=r.
    low=min(e[1]-e[2]-e[3] for f in row for e in f.to_dict())
    degree=max(e[0]+e[3] for f in row for e in f.to_dict())
    result=[]
    for f in row:
        terms=defaultdict(dict)
        for (n,u,a,c,k),val in f.to_dict().items():
            assert (u-a-c-low)%2==0
            terms[n,c][(u-a-c-low)//2,a,degree-n-c,k]=val
        result.append(sum((R.from_dict(d)*(T*T+T+1)**n*(-U*T*T-1)**c
                           for (n,c),d in terms.items()),ZERO))
    return strip(result)


def jacobian(forms):
    rows=[]
    for row in forms:
        derivatives=[]
        for j in (0,2,3):
            f=ZERO
            for m,source in zip(COLUMNS,row):
                if m[j]:
                    ex=list(m)
                    ex[j]-=1
                    f+=source*m[j]*math.prod((v**k for v,k in zip(V,ex)),start=ONE)
            derivatives.append(f)
        rows.append(strip(derivatives))
    return rows


def determinant(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])
            +a[2]*(b[0]*c[1]-b[1]*c[0]))


def proportional(f,g):
    assert f and g
    assert f*g.leading_coefficient()==g*f.leading_coefficient()


def check():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    forms=[transform(row) for row in source_matrix()]
    rows=jacobian(forms)
    normalized=list(zip(*(strip(col) for col in zip(*rows))))
    fa=strip([determinant(normalized[3],normalized[4],normalized[10])])[0]
    fb=strip([determinant(normalized[0],normalized[1],normalized[10])])[0]
    proportional(fa,K*(S-U*U*T))
    proportional(fb,K*(S*U*T*T+S-2*U*U*T))

    fixed=[strip([f.subs({'k':0}) for f in row]) for row in forms]
    rows=jacobian(fixed)
    a,b,c=rows[1]
    x,y,z=rows[3]
    d,p,q=a*y-b*x,b*z-c*y,c*x-a*z
    common=d.gcd(p).gcd(q)
    d,p,q=(v//common for v in (d,p,q))
    proportional(d,T*T*(S-1)*(S+1)*(S*T-U))
    assert all(A*p+B*q+C*d==0 for A,B,C in rows)
    def constant(row):
        return strip([row[0]*d*d+row[1]*q*d+row[5]*p*d+row[6]*p*q+row[8]*p*p])[0]
    first,second=map(constant,(fixed[1],fixed[2]))
    f=3*S*S*T**3-2*S*U*T*T-2*S*T*T-2*S*T+U*T+U+1
    g=2*S**3*T**4-S*S*U*T**3-S*S*T**3-S*S*T*T+U
    proportional(first,f)
    proportional(second,g)
    proportional(strip([f.resultant(g,1)])[0],(S*T-1)**2*(S*T*T-1)**2)
    signal.alarm(0)
    print('PASS moving boundary J: all k admit no affine phase line; lengths at most 6, or 5 at k=0')


if __name__=='__main__':
    check()
