#!/usr/bin/env python3
"""An intersecting second parent of intrinsic ratio zero contradicts native Q10."""
import hashlib
import json
import resource
import signal
from math import prod

from flint import fmpq_mpoly, fmpq_mpoly_ctx

import first_I_gdim310_mixed_incidence as source
import verify_first_I_gdim307_positive_distinct_roots_empty as joint


def phases_on_chart(images,units):
    raw,frame=source.source()
    rows=source.specialize(raw,images,units)
    remain,free,pivots=source.eliminate(rows[:12],units)
    free=free+[6];size=len(free)
    span=joint.backsolve(pivots,free,source.Z,source.O)
    frame=source.transform(sum(frame,[]),images)
    columns=source.strip([sum((q*span[k][l] for k,q in enumerate(frame[n:n+7])),source.Z)
                          for n in range(0,len(frame),7) for l in range(size)],units)
    S=fmpq_mpoly_ctx.get(source.B.names()+tuple('t'+str(i) for i in range(size)))
    lift=lambda f:S.from_dict({m+(0,)*size:c for m,c in f.to_dict().items()})
    variable=S.gens()[-size:]
    ev=lambda row:sum((lift(q)*z for q,z in zip(row,variable)),S.constant(0))
    phases=[ev(columns[k:k+size]) for k in range(0,len(columns),size)]
    last=source.normal(rows[-1],pivots,units)
    return S,lift,phases,{k:ev([row[i] for i in free]) for k,row in remain.items()},ev([last[i] for i in free])


def original_quadric(number,phases,lift,parameters):
    ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(12))+('x','y','t'))
    assert hashlib.sha256(joint.QFILE.read_bytes()).hexdigest()=='5f49b4214c114ee0818528d42414e42b91f886318cc34151ea223ce5c424f55b'
    data=json.loads(joint.QFILE.read_text())
    names=data['known_six_quadrics']+[row['quadric'] for row in data['records']]+[data['reflected_quadric']]
    f=fmpq_mpoly(names[number],ctx);degree=f.degrees()[12:]
    return sum(lift(q*prod(n**i*d**(z-i) for i,(n,d),z in zip(m[12:],parameters,degree)))*
               prod(v**i for i,v in zip(m[:12],phases) if i) for m,q in f.to_dict().items())


def proportional(actual,expected,units):
    coefficient,remainder=divmod(actual,expected)
    assert not remainder and coefficient
    for z in units:
        while not coefficient%z:
            coefficient/=z
    assert coefficient.is_constant()


def verify():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    h,p,u,A,C,j=source.B.gens();one=source.O
    images=[(h,one),(p,one),(u,one),(h,u),(C,one),(source.Z,one)]
    S,lift,phase,rows,beta=phases_on_chart(images,source.BASE)
    q=original_quadric(10,phase,lift,[(1-h*h*p,h),(h-p,one),(u*u+1,u)])
    h,p,u,A,C,j,a,b,d=S.gens();s=u*u;X=h**3;Y=h*h*p;Z=h*u*C;G=X+Z+s
    H=h*d+2*(s-1)*a
    R=h*d*G+H*(s*(X-Y+Z+1)+Z)
    Q=h*d*G+H*(-s*Y+Z-s*s+s)
    units=[h,u,u-1,u+1]
    proportional(beta,H,units)
    proportional(rows[3],R,units)
    proportional(q,d*Q,units)
    assert R-Q==s*H*G
    signal.alarm(0)
    print('PASS mixed intersecting zero-ratio parent: native Q10 and row 3 force the forbidden G=0 via the second pairing')


if __name__=='__main__':
    verify()
