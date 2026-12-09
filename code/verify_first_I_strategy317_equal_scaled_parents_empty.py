#!/usr/bin/env python3
"""Original additive table for the complete a=u²A locus."""
import resource
import signal
from flint import fmpq
from first_I_ex313_additive_parent_table import S,SO,SZ,s,H,k,d,det3,primitive,table

def clear_denominator(poly,numer,denom,degree):
    return sum((c*s**i*k**a*numer**b*denom**(degree-b)
                for (i,j,a,b),c in poly.to_dict().items()),SZ)

def verify():
    gates=(s,s-1,k,k-1,k+1,k-2,k-3,d,s*d-1)
    rows=[[p.compose(s,s,k,d) for p in row] for row in table()]
    alpha=(3*k-5)*(k+1);beta=(3*k-1)*(k-3)
    for row,needed in zip(rows[:2],(alpha*s*d-beta,(s+1)*(s*d+1))):
        assert not any(row[1:])
        assert primitive(row[0],gates)==primitive(needed,gates)
    assert beta.subs({'k':fmpq(5,3)})!=0
    first=[]
    for row in rows[2:5]:
        values=[p.subs({'s':-1}) for p in row]
        degree=max(p.degrees()[3] for p in values)
        first.append([clear_denominator(p,-beta,alpha,degree) for p in values])
    assert primitive(det3(first),gates+(3*k-5,))==SO

    phi=3*(k-1)**2-4
    assert alpha+beta==2*phi
    second=[]
    for row in rows[2:6]:
        degree=max(p.degrees()[3] for p in row)
        second.append([clear_denominator(p,-SO,s,degree)%phi for p in row])
    norms=[]
    for j in (2,3):
        p=det3([second[i] for i in (0,1,j)])%phi
        norms.append((p*p.compose(s,H,2-k,d))%phi)
    assert primitive(norms[0].gcd(norms[1]),(s,s-1))==SO

if __name__=='__main__':
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    verify()
    print('PASS. The transverse ordinary chart satisfies a≠u²A for all phase ratios and coefficients.')
