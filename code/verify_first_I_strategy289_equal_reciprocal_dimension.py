#!/usr/bin/env python3
"""One-dimensional bound for all equal intrinsic ratios with Aa=1."""
from collections import defaultdict
from functools import reduce
import resource
import signal

from flint import fmpq_mpoly_ctx
from verify_first_I_gdim280_unrestricted_parent import COLUMNS, source_matrix
from verify_first_I_strategy279_joint_nil_phase import Q, projected_forms, reciprocal

R = fmpq_mpoly_ctx.get(('N','X','z','s','r','h','k','p'))
N,X,z,s,r,h,k,p = R.gens()
one,zero = R.constant(1),R.constant(0)
qm = k*k-2*k-1
qp = k*k+2*k-1
units = (s,r,k,s-1,s+1,r-1,s-r*r,k-1,k+1,qp)


def monic(f):
    return f/f.leading_coefficient() if f else f


def strip(f,gates):
    if f:
        for q in gates:
            while not f%q:
                f //= q
    return monic(f)


def blocks(f,indices):
    result = {}
    for m,value in f.to_dict().items():
        key = tuple(m[i] for i in indices)
        e = list(m)
        for i in indices:
            e[i] = 0
        result.setdefault(key,{})[tuple(e)] = value
    return {t:R.from_dict(v) for t,v in result.items()}


def sub(f,i,num,den=one):
    if not f:
        return f
    ps = blocks(f,(i,))
    degree = max(t[0] for t in ps)
    return sum((q*num**a*den**(degree-a) for (a,),q in ps.items()),zero)


def distinct(polys):
    unique = []
    for q in polys:
        if q and q not in unique:
            unique.append(q)
    return unique


def paired(first,second):
    maps = []
    for side,f in enumerate((first,second)):
        terms = defaultdict(int)
        for (n,u,A,C,K,a,c,j),v in f.to_dict().items():
            terms[n,C,c,u-A-C+a-c,A-a+side,K+j] += v
        maps.append({m:v for m,v in terms.items() if v})
    pu = min(m[3] for t in maps for m in t)
    pr = min(m[4] for t in maps for m in t)
    degree = max(sum(m[:3]) for t in maps for m in t)
    result = zero
    for j,t in enumerate(maps):
        groups = defaultdict(dict)
        for (n,C,c,u,rr,K),v in t.items():
            assert (u-pu)%2==0
            groups[n,C,c][0,0,0,(u-pu)//2,rr-pr,0,K,0] = v
        row = zero
        for (n,C,c),coefficients in groups.items():
            row += (R.from_dict(coefficients)*(r*r+r+1+r*z*N)**n
                    *(z*(X-p)/2-r-1)**C*(s*(z*(X+p)/2-r-1))**c*r**(degree-n-c))
        result += row*(1+p if j else 1-p)
    result = strip(result,units+(z,p,p-1,p+1))
    parts = []
    for parity in (0,1):
        polynomial = R.from_dict({m[:5]+(m[7]//2,m[6],0):v for m,v in result.to_dict().items()
                                  if m[7]%2==parity})
        parts.append(strip(polynomial,units+(h,h-1)))
    return distinct(parts)


def sources():
    n,u,A,C,K,a,c,j = Q.gens()
    E = n*u*A-n*A*A+(u*u-1)*A*C+u*A**3-1
    B = n*u*u*A*a-n*u*A-u*u*A*C+(u*u-1)*A*c+u*u*C*a+u*u-u*A*A*a
    native = projected_forms()
    lin = [(2*u*u*K*E,(K*K-1)*B),
           (u*u*(j*j-1)*reciprocal(B,2),2*j*reciprocal(E,2)),native[0],native[2]]
    return (distinct([g for a,b in lin for g in paired(a,b)]),
            distinct([g for i in (1,3,4,5) for g in paired(*native[i])]))


def gcd(polys):
    return monic(reduce(lambda a,b:a.gcd(b),polys))


def generic_source(linear,quadratic):
    crden = 2*r*k
    crn = -(r+1)*(k*k-1)
    crx = 2*r*(k*k-k-1)
    determinant = linear[1].derivative(0)*linear[2].derivative(1)-linear[1].derivative(1)*linear[2].derivative(0)
    assert strip(determinant,units)==qm
    def cramer(f):
        table = blocks(f,(0,1))
        degree = max(sum(t) for t in table)
        return sum((a*crn**i*crx**j*crden**(degree-i-j) for (i,j),a in table.items()),zero)
    assert not cramer(linear[1]) and not cramer(linear[2])
    condition = blocks(cramer(linear[0]),(5,))
    hden,hnum = condition[1,],-condition[0,]
    content = hden.gcd(hnum)
    hden,hnum = hden//content,hnum//content
    assert strip(content,units)==one and strip(hnum-hden,units)==one
    base = r*(s-1)*qp
    shift = (s-r*r)*(k*k-1)
    assert hnum*(base-shift)==hden*(base+3*shift)
    # The variable h is reused for x=(s-r^2)/(r(s-1)) after eliminating p^2.
    def projected(f):
        q = strip(sub(cramer(f),5,hnum,hden),units+(hden,hnum,qm))
        q = sub(q,3,r*(h-r),r*h-1)
        return strip(q,(r,r-1,r+1,k,k-1,k+1,qp,qm,h,z))
    affine,shape = projected(quadratic[0]),projected(quadratic[1])
    polar = blocks(shape,(4,))
    assert set(polar)=={(0,),(1,),(2,)} and polar[0,]==polar[2,]
    rd,rn = polar[2,],-polar[1,]
    assert strip(rd,(k,k-1,k+1,h))==one
    cs = blocks(affine,(2,))
    assert set(cs)=={(0,),(1,)}
    const,slope = cs[0,],cs[1,]
    assert strip(const,(r-1,r+1,k,h))==monic(h*k-1)
    coef = blocks(slope,(4,))
    assert set(coef)=={(0,),(1,),(2,)} and coef[0,]==coef[2,]
    reduced_slope = coef[2,]*rn+coef[1,]*rd
    assert strip(sub(reduced_slope,5,one,k),units)==k**3-3*k*k+k-1
    return rn,rd,const,slope


def sample(data):
    rn,rd,const,slope = data
    prime = 65537
    def inv(value):
        return pow(value%prime,-1,prime)
    def cv(value):
        return int(value.p)*inv(int(value.q))%prime
    def value(f,rr=0):
        return cv(f(0,0,0,0,rr,8,2,0))
    sx,sk = 8,2
    trace = value(rn)*inv(value(rd))%prime
    square = (sk*sk+2*sk-1+3*sx*(sk*sk-1))*inv(sk*sk+2*sk-1-sx*(sk*sk-1))%prime
    roots = lambda a:[i for i in range(prime) if i*i%prime==a%prime]
    native = source_matrix()
    def evaluate(row,coords,phase):
        values = [0,0]
        for (a,b,c,e),q in zip(COLUMNS,row):
            coefficient = cv(q(*coords))
            values[c] += coefficient*pow(phase[0],a,prime)*pow(phase[1],b,prime)*pow(phase[2],e,prime)
        return [v%prime for v in values]
    minors = []
    for d in roots(trace*trace-4):
        rr = (trace+d)*inv(2)%prime
        ss = rr*(sx-rr)*inv(rr*sx-1)%prime
        zz = -value(const,rr)*inv(value(slope,rr))%prime
        n = ((rr*rr+rr+1)*inv(rr)-zz*(rr+1)*(sk*sk-1)*inv(2*rr*sk))%prime
        for pp in roots(square):
            L = (-rr-1+zz*((sk*sk-sk-1)*inv(sk)-pp)*inv(2))%prime
            phase = ((ss+rr)%prime,(1-ss*ss)*pp%prime,(1-ss*ss)*(1-pp)%prime)
            for u in roots(ss):
                coords = (n,u,rr*inv(u)%prime,L*inv(u)%prime,sk)
                a,b = evaluate(native[0],coords,phase),evaluate(native[10],coords,phase)
                minors.append((a[0]*b[1]-a[1]*b[0])%prime)
    assert sorted(minors)==sorted([21965,43572,6464,59073,6926,58611,22174,43363])


def norm(f):
    return (f*sub(f,6,2-k))%qm


def singular_source(linear,quadratic):
    assert strip(linear[1]%qm,units)==X-1
    f = strip(sub(linear[0]%qm,1,one),units)
    parts = blocks(f,(0,))
    den,num = parts[1,],-parts[0,]
    assert strip(den,units)==s-r
    assert strip(sub(f,3,r),units+(r-1,))==h+one/3
    equations = distinct([strip(sub(sub(q%qm,1,one),0,num,den)%qm,units) for q in quadratic])
    c = [blocks(q,(2,)) for q in equations]
    assert all(set(t)=={(0,),(1,)} for t in c)
    minors = [strip((c[i][0,]*c[j][1,]-c[i][1,]*c[j][0,])%qm,units+(s-r,))
              for i,j in [(0,1),(1,4),(2,3),(0,3)]]
    assert gcd([norm(q) for q in minors])==one
    gate = units+(s-r,)
    F = 2*r*(s-1)*(h-1)-(s-r*r)*(h+3)
    A = r*(s-1)-k*(s-r*r)
    B = s*r+s*k+r*r*k+r
    assert strip(c[0][0,],gate)==monic((3*h+1)*A)
    assert strip(c[1][0,],gate)==monic(B*F)
    def at(f,i,n,d=one):
        return sub(f,i,n,d)%qm
    lead = c[0][1,]
    assert strip(at(at(lead,5,-one/3),4,-one),units)==one
    assert at(at(lead,5,-one/3),3,-r*(k*r+1),r+k)
    assert at(at(lead,3,k*r*r-r,k-r),5,2*k+3,2*k-1)
    assert strip(at(B,3,k*r*r-r,k-r),units)==one
    # s=r: h=-1/3, X=1. The remaining fibre has coordinates N,z.
    fixed = distinct([strip(at(at(at(q%qm,1,one),3,r),5,-one/3),units) for q in quadratic])
    ff = [blocks(q,(2,)) for q in fixed]
    assert all(set(t)=={(0,),(1,)} for t in ff)
    det = (ff[0][0,]*ff[1][1,]-ff[0][1,]*ff[1][0,])%qm
    assert det and strip(gcd([norm(t) for b in ff for t in b.values()]),units)==one


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    linear,quadratic = sources()
    assert (len(linear),len(quadratic))==(3,8)
    sample(generic_source(linear,quadratic))
    singular_source(linear,quadratic)
    print('PASS. All normalized equal-ratio Aa=1 candidates lie in dimension at most one.')


if __name__=='__main__':
    main()
