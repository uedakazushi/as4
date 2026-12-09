#!/usr/bin/env python3
"""Dimension at most one on two boundary planes in the second trace, including k=0."""
import resource
import signal

from flint import nmod_mat
from verify_first_I_unrestricted_second_trace import PAR, P, determinant_dp, sources

S,A,K=PAR.gens()
EIGHT=(tuple(range(8)),(0,1,2,3,4,5,8,10))
SEVEN=(
    (tuple(range(7)),tuple(range(7))),
    ((3,4,8,10,11,12,13),(0,2,4,5,6,7,8)),
    ((1,3,5,7,9,10,12),(0,1,3,5,6,7,8)),
    ((0,1,3,6,10,11,14),(0,1,2,3,6,7,8)),
)


def restrict(rows,case):
    value=(-S-A,-S*A-1)[case]
    powers=[value**e for e in range(4)]
    def substitute(f):
        cs=[{} for _ in powers]
        for (s,a,c,k),w in f.to_dict().items():
            cs[c][s,a,k]=w
        return sum((PAR.from_dict(d)*z for d,z in zip(cs,powers)),PAR.constant(0))
    return [[substitute(f) for f in row] for row in rows]


def strip(fs,gates):
    common=fs[0]
    for f in fs[1:]:
        common=common.gcd(f)
    out=list(fs)
    for g in gates:
        while common and not common%g:
            common//=g
            out=[f//g for f in out]
    return out


def interpolate(matrix):
    # Each evaluation is a bivariate determinant, the true k degree is bounded row by row.
    degree=int(sum(max(f.degrees()[2] for f in row) for row in matrix))
    vals=[determinant_dp([[f.subs({'c':j}) for f in row] for row in matrix]) for j in range(2,degree+3)]
    polynomial=PAR.constant(0)
    basis=PAR.constant(1)
    for j in range(degree+1):
        polynomial+=basis*vals[0]
        vals=[b-a for a,b in zip(vals,vals[1:])]
        basis=basis*(K-j-2)/(j+1)
    return polynomial


def projected(rows,ids,columns,gates,degree_variable):
    mat=[strip([rows[i][j] for j in columns],gates) for i in ids]
    mat=list(zip(*(strip(col,gates) for col in zip(*mat))))
    value=interpolate(mat) if degree_variable else determinant_dp(mat)
    return strip([value],gates)[0]


def exclude_zero(rows,case,gates):
    zs=[[f.subs({'c':0}) for f in row] for row in rows]
    constraints=[]
    for idx in (0,1,2+case):
        ids,cols=SEVEN[idx]
        other=sorted(set(range(1,9))-set(cols))
        for j in other:
            assert not projected(zs,ids,cols[1:]+(j,),gates,False)
        f=projected(zs,ids,cols,gates,False)
        assert f
        constraints.append(f)
    polys=[]
    for g in constraints[1:]:
        r=constraints[0].resultant(g,1)
        assert r and r.degrees()[1:]==(0,0)
        polys.append(strip([r],(S,S-1,S+1))[0])
    assert polys[0].degrees()[0]==(343,238)[case]
    assert polys[0].gcd(polys[1]).is_constant()


def check():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    source=sources()
    for case in (0,1):
        rows=restrict(source,case)
        common=(S,S-1,S+1,A,A-1,A+1,A*A+1,A*A+A+1)
        h=(S*A-1,S*A*A-1)[case]
        gates=common+(K-1,K+1,K*K+2*K-1,h)
        # A nonzero b=0 phase at every allowed point, also when S+A=0.
        if case==0:
            x0,x1,x2=2*A*(S+A),2*A*(1-S*S),-(3*S*A+2*S+2*A**3+A*A)
        else:
            x0=2*A*(S+1)
            x1=(1-S)*x0
            x2=-(S*A*A+3*S*A+S+A*A+A+1)
        for row in rows:
            assert not (row[3]*x1*x2+row[4]*x1*x1+row[6]*x0*x2+row[7]*x0*x1+row[8]*x0*x0)
        polynomials=[projected(rows,ids,tuple(range(8)),gates,True) for ids in EIGHT]
        assert polynomials[0].gcd(polynomials[1])==(K*(S+A)**2,K)[case]
        if case==0:
            ix=(0,1,2,3,5,6,7,8)
            minor=[[rows[i][j](3,-3,7) for j in ix] for i in range(8)]
            values=[[int(q.p)*pow(int(q.q),-1,P)%P for q in r] for r in minor]
            assert nmod_mat(values,P).det()
        exclude_zero(rows,case,common+(h,))
    signal.alarm(0)
    print('PASS both trace boundary planes: parent dimension at most one and k=0 excluded everywhere')


if __name__=='__main__':
    check()
