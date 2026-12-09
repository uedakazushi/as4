#!/usr/bin/env python3
"""Exclude the whole transverse additive chart a=u²A and d=u⁻² in characteristic zero."""
import itertools
import resource
import signal
from functools import reduce
from flint import fmpq_mat, fmpq_mpoly_ctx
import first_I_ex311_ordinary_joint as native

P=fmpq_mpoly_ctx.get(('s','r','k','x','y','L','l'))
ps,r,k,x,y,L,l=P.gens()
p_units=(ps,ps-1,r,k,k-1,k+1,k-2,k-3)
R=fmpq_mpoly_ctx.get(('s','m','h','D','B'))
s,m,h,D,B=R.gens()
one,zero=R.constant(1),R.constant(0)
units=(s,s-1,m,h,h-1,h+1,h-2,h+2)
T=fmpq_mpoly_ctx.get(('s','h'))
ts,th=T.gens()
tu=(ts,ts-1,th,th-1,th+1,th-2,th+2)
minors=((1,3,4,8,10,11,12),(0,2,5,8,9,10,13),
        (0,1,4,8,9,10,13),(0,2,3,6,7,8,11))

def strip(f,gates):
    if not f:return f
    for a in gates:
        while not f%a:f//=a
    return f/f.leading_coefficient()

def project(f):
    # Substitute a=ur, A=r/u, C=L/u, c=u*l, d=1/u² and j=2-k.
    def weight(v):return v[2]-v[3]-v[4]+v[6]+v[7]-2*v[9]
    terms=f.to_dict()
    low=min(map(weight,terms))
    pieces={}
    for v,c in terms.items():
        i=weight(v)-low
        assert i%2==0
        mon=(i//2,v[3]+v[6],v[5],v[0],v[1],v[4],v[7])
        bag=pieces.setdefault(v[8],{})
        bag[mon]=bag.get(mon,0)+c
    return strip(sum((P.from_dict(b)*(2-k)**i for i,b in pieces.items()),P.constant(0)),p_units)

def graph():
    den=4*h*(s-1)
    u=(4*h*h-2)*B*(s-1)-4*h*(h*h-2)*(s+1)*D
    n=3*h*(h*h-2)*(s+1)*D-(3*h*h-2)*B*(s-1)
    w=-(h*h+2)*u-(2*h*h+2)*n
    dev=((2*h*u+den*D)/2,(2*h*u-den*D)/2,(2*h*n+w)/2,(2*h*n-w)/2)
    assert dev[0]-dev[1]==den*D
    assert 3*(dev[0]+dev[1])+4*(dev[2]+dev[3])==den*B
    return den,dev

def restrict_to_graph(f):
    p=project(f)
    if not p:return zero
    den,dev=graph()
    inp=[v*den+q for v,q in zip((m+2,2*m+1,-m-1,-m-1),dev)]
    terms=p.to_dict()
    def weight(v):return v[1]-v[3]-2*v[4]-v[5]-v[6]
    low=min(map(weight,terms));degree=max(sum(v[3:]) for v in terms)
    out=zero
    for v,c in terms.items():
        n=weight(v)-low
        assert n%3==0
        z=c*s**v[0]*(h+1)**v[2]*m**(n//3)*den**(degree-sum(v[3:]))
        for q,e in zip(inp,v[3:]):z*=q**e
        out+=z
    return strip(out,units)

def det(rows):
    a=[list(row) for row in rows]
    ctx=a[0][0].context();prev=ctx.constant(1);sign=1
    for j in range(len(a)-1):
        pivot=next((i for i in range(j,len(a)) if a[i][j]),None)
        if pivot is None:return ctx.constant(0)
        if pivot!=j:a[pivot],a[j]=a[j],a[pivot];sign=-sign
        q=a[j][j]
        for i in range(j+1,len(a)):
            for c in range(j+1,len(a)):
                a[i][c]=(a[i][c]*q-a[i][j]*a[j][c])/prev
        prev=q
    return sign*a[-1][-1]

def chart_check(res):
    rows=[]
    for i in (10,23):
        f=project(res[i]);assert not restrict_to_graph(res[i])
        co=[f.derivative(c) for c in (3,4,5,6)]
        assert max(sum(v[3:]) for v in f.monoms())==1
        rows.append([r*co[0],co[1],r*co[2],r*co[3]])
    o=P.constant(1);z=P.constant(0)
    assert strip(det(rows+[[o,-o,z,z],[3*o,3*o,4*o,4*o]]),p_units)==o

def symmetry(f,swap,reflect):
    a=f.degrees()[0]
    w=max(v[1]+v[3]+v[4] for v in f.monoms())
    terms={}
    for (ss,mm,hh,dd,bb),v in f.to_dict().items():
        ix=(a-ss if swap!=reflect else ss,w-mm-dd-bb if reflect else mm,hh,dd,bb)
        terms[ix]=v*(-1)**((hh if swap else 0)+(dd if reflect else 0))
    return strip(R.from_dict(terms),units)

def equations():
    res,_=native.joint_phases()
    chart_check(res)
    rows=[restrict_to_graph(res[i]) for i in (14,21)]
    for q in range(3):
        f=restrict_to_graph(native.quadric(q))
        rows.extend(symmetry(f,a,b) for a,b in itertools.product((0,1),repeat=2))
    return rows

def projections(rows):
    mon=((0,0,1),(0,0,2),(0,1,0),(0,1,1),(0,2,0),(1,0,1),(1,1,0))
    matrix=[]
    for f in rows:
        bags={p:{} for p in mon}
        for (ss,mm,hh,dd,bb),co in f.to_dict().items():bags[mm,dd,bb][ss,hh]=co
        matrix.append([T.from_dict(bags[p]) for p in mon])
    gamma=th*th-2
    cut=[strip(det([matrix[i] for i in ids]),tu+(gamma,)) for ids in minors]
    u=cut[2].resultant(cut[3],0);v=cut[0].resultant(cut[1],0)
    p=th*th+2*th+2;q=th*th-2*th+2;t=th**6-12*th**4+12*th*th-16
    assert u.gcd(v)==th**6*gamma**2*p*q*t*t
    return cut,[(p,ts+1),(q,ts+1),(t,ts**2+ts*(-th**4+8*th**2+8)/6+1)]

def slope_equations(rows):
    f=rows[0]
    assert strip(f.subs({'D':0}),units)==B*B
    g=f.compose(s,m,h,D,D*B)/D
    a=g.derivative(1);b=-(g-a*m).subs({'D':0});c=-(g-a*m).derivative(3)
    assert strip(a,units)==one and g==a*m-b-D*c
    def substitute(f):
        degree=f.degrees()[1]
        z=zero
        for (ss,mm,hh,dd,bb),v in f.to_dict().items():
            z+=v*s**ss*h**hh*D**dd*(D*B)**bb*(b+D*c)**mm*a**(degree-mm)
        return strip(z,units+(D,))
    eq=list(map(substitute,rows[1:]))
    first=eq.pop(0)
    slope=first.derivative(3);const=first.subs({'D':0})
    assert first==slope*D+const and strip(const,units)==one
    def remainder(f):
        degree=f.degrees()[3]
        z=zero
        for (ss,mm,hh,dd,bb),v in f.to_dict().items():
            assert mm==0
            z+=v*s**ss*h**hh*B**bb*slope**(degree-dd)*(-const)**dd
        return strip(z,units)
    return list(map(remainder,eq)),slope,b*slope-const*c

def span(forms,target,axis,cap,red,basis):
    gen=target.context().gens()[axis]
    rows=[]
    for f in map(red,forms):
        if f:
            rows.extend(red(b*gen**i*f) for i in range(cap+1-f.degrees()[axis]) for b in basis)
    columns=sorted(set().union(target.monoms(),*(q.monoms() for q in rows)))
    coeff=[[q[i] for i in columns] for q in rows]
    rank=fmpq_mat(coeff).rank()
    assert rank==fmpq_mat(coeff+[[target[i] for i in columns]]).rank()

def finite(cuts,pairs,forms):
    def lift(f):return R.from_dict({(i,0,j,0,0):c for (i,j),c in f.to_dict().items()})
    for phi,psi in pairs:
        span(cuts,psi,0,5,lambda f:f%phi,[th**i for i in range(phi.degrees()[1])])
        u,v=lift(phi),lift(psi)
        basis=[h**i*s**j for i in range(u.degrees()[2]) for j in range(v.degrees()[0])]
        span(forms[:9],one,4,3,lambda f:(f%v)%u,basis)

def exceptional(rows):
    gamma=h*h-2;gs=(s,s-1,D)
    f=strip(rows[0]%gamma,units)
    assert f==m*D-D-B*B
    eq=[strip(q.compose(s,1+B**2*D,h,D,D*B)%gamma,gs) for q in rows[1:]]
    first=eq.pop(0);c=first.subs({'D':0});e=first.derivative(3)
    assert first==e*D+c and strip(c,units)==one
    def elim(f):
        q=f.derivative(3)
        assert not q.derivative(3)
        return strip(((f-q*D)*e-q*c)%gamma,(s,s-1))
    p=list(map(elim,eq))
    def norm(q):return (q*q.compose(s,m,-h,D,B))%gamma
    resultants=[norm(p[0].resultant(p[i],0)%gamma) for i in (1,4,5)]
    g=reduce(lambda l,r:l.gcd(r),resultants)
    assert strip(g,(B-1,B+1))==one
    assert not e.subs({'B':-1}) and not (e-c).subs({'B':1})

def verify():
    rows=equations()
    cuts,pairs=projections(rows)
    forms,_,_=slope_equations(rows)
    finite(cuts,pairs,forms)
    exceptional(rows)

if __name__=='__main__':
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    verify()
    print('PASS. The additive transverse stratum a=u²A, d=1/u² is empty at all first-form coefficients.')
