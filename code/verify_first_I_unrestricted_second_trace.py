#!/usr/bin/env python3
"""Project the genuine fifteen rows on n=1+u/A+A/u, with k unrestricted."""
from collections import defaultdict
import gzip
import hashlib
import json
import resource
import signal
from pathlib import Path

from flint import fmpq_mpoly, fmpq_mpoly_ctx, nmod_mat, nmod_poly

ROOT=Path(__file__).resolve().parents[1]
FILE=ROOT/'research_inputs/first_I_diagonal_global_physical_beta_unit_original15Q_P_square_linear_affine_three_phase_expected_rows.json.gz'
HASH='0eeb3fe2e63d66cec1bd7f49624941dadcde49b4a31799a70fa26d614f60c48d'
SRC=fmpq_mpoly_ctx.get(('n','u','A','C','k'))
POL=fmpq_mpoly_ctx.get(('s','a','c','k'))
PAR=fmpq_mpoly_ctx.get(('s','a','c'))
S,A,C,K=POL.gens()
DIV=(0,1,0,1,1,0,1,1,1)
MIXED=(1,3,6)
ANCHORS=((0,1,2,3,4,5,8,10,12),(0,1,2,3,4,5,6,10,12))
P=65537


def normalize(row):
    # u^2=s, A_original=u*a, C_original=c/u, n=(1+a+a^2)/a.
    low=min(e[1]+e[2]-e[3] for f in row for e in f.to_dict())
    shift=max(e[0]-e[2] for f in row for e in f.to_dict())
    numerator=1+A+A*A
    powers=[(numerator**i).to_dict() for i in range(1+max(e[0] for f in row for e in f.to_dict()))]
    result=[]
    for f in row:
        data=defaultdict(int)
        for (n,u,a,c,k),coeff in f.to_dict().items():
            degree=u+a-c-low
            assert degree%2==0
            for mon,val in powers[n].items():
                data[degree//2,a+shift-n+mon[1],c,k]+=coeff*val
        result.append(POL.from_dict(data))
    common=result[0]
    for f in result[1:]:
        common=common.gcd(f)
    for gate in (S,S-1,S+1,A,A-1,A+1,A*A+1,A*A+A+1,K-1,K+1,K*K+2*K-1):
        while not common%gate:
            common//=gate
            result=[f//gate for f in result]
    scale=next(f.leading_coefficient() for f in result if f)
    return [f/scale for f in result],common


def sources():
    assert hashlib.sha256(FILE.read_bytes()).hexdigest()==HASH
    with gzip.open(FILE,'rt') as stream:
        data=json.load(stream)
    polys=[{tuple(m):fmpq_mpoly(f,SRC) for m,f in data['expected_all15_Q_in_x0_x1_x2_b'][str(i)]}
           for i in range(15)]
    mons=sorted(set().union(*(row.keys() for row in polys)))
    assert len(mons)==9 and [j for j,m in enumerate(mons) if m[2]]==list(MIXED)
    M=[]
    for row in polys:
        fs,common=normalize([row.get(m,SRC.constant(0)) for m in mons])
        assert common.is_constant()
        M.append(fs)
    gamma,common=normalize([fmpq_mpoly(f,SRC) for f in data['expected_P_beta_square_primitive_linear_unit_coefficients']])
    H=S*A**3+A*C+1
    assert common==H
    bound=(K*K-1)*(K*K+2*K-1)*A*S*(S+1)*(S-1)**2*H**2
    q,rem=divmod(gamma[2],bound)
    assert not rem and q and q.is_constant()
    return M


def determinant3(rows):
    a,b,c=rows
    return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])
            +a[2]*(b[0]*c[1]-b[1]*c[0]))


def primitive(vector):
    common=vector[0]
    for poly in vector[1:]:
        common=common.gcd(poly)
    return [p//common for p in vector] if common else list(vector)


def relations(rows,ip,jp):
    # Cramer's identities on three pivot rows hold on every row as polynomials.
    block=[[rows[i][j] for j in jp] for i in ip]
    det=determinant3(block)
    assert det
    out={}
    for j in range(len(rows[0])):
        if j in jp:
            continue
        numerators=[]
        for z in range(3):
            minor=[line[:] for line in block]
            for l,i in enumerate(ip):
                minor[l][z]=rows[i][j]
            numerators.append(determinant3(minor))
        den,*ws=primitive([det,*numerators])
        assert all(den*line[j]==sum((w*line[col] for w,col in zip(ws,jp)),PAR.constant(0))
                   for line in rows)
        out[j]=(den,ws)
    return out


def boundary(M):
    counts=[(3 if i==10 else 6) for i in range(15)]
    H=[[f//(K*K-1)**DIV[j] for j,f in enumerate(row)] for row in M]
    assert sum(DIV)==6 and all(H[i][j]*(K*K-1)**DIV[j]==f
                               for i,row in enumerate(M) for j,f in enumerate(row))
    top=[]
    next_coeff=[]
    for i,row in enumerate(H):
        highest=[]
        second=[]
        for j,f in enumerate(row):
            d=counts[i]-(j in MIXED)-2*DIV[j]
            assert f.degrees()[3]<=d
            terms=f.to_dict()
            highest.append(PAR.from_dict({m[:3]:v for m,v in terms.items() if m[3]==d}))
            second.append(PAR.from_dict({m[:3]:v for m,v in terms.items() if m[3]==d-1}))
        top.append(highest)
        next_coeff.append(second)
    ip=(0,2,10)
    jp=(0,1,2)
    for sign in (-1,1):
        matrix=[]
        for row in H:
            dest=[]
            for f in row:
                dd=defaultdict(int)
                for m,v in f.to_dict().items():
                    dd[m[:3]]+=v*sign**m[3]
                dest.append(PAR.from_dict(dd))
            matrix.append(dest)
        relations(matrix,ip,jp)
    rel=relations(top,ip,jp)
    # Rank of the coefficient after one k^{-1} is removed from the last six columns.
    indices=ANCHORS[0]
    first=[]
    for i in indices:
        row=top[i][:3]
        for j in range(3,9):
            d,ws=rel[j]
            row.append(d*next_coeff[i][j]-sum((w*next_coeff[i][c] for w,c in zip(ws,jp)),PAR.constant(0)))
        first.append(row)
    first=[primitive(z) for z in zip(*(primitive(col) for col in zip(*first)))]
    piv=[indices.index(q) for q in ip]
    pivot_matrix=[first[q][:3] for q in piv]
    det=determinant3(pivot_matrix)
    assert det
    schur=[]
    for i,row in enumerate(first):
        if i in piv:
            continue
        ns=[]
        for j in range(3):
            mat=pivot_matrix[:]
            mat[j]=row[:3]
            ns.append(determinant3(mat))
        den,*ws=primitive([det,*ns])
        schur.append(primitive([den*row[j]-sum((w*first[q][j] for w,q in zip(ws,piv)),PAR.constant(0))
                                for j in range(3,9)]))
    schur=list(zip(*(primitive(col) for col in zip(*schur))))
    relations(schur,(0,1,2),(0,2,3))


def determinant(rows):
    rows=[row[:] for row in rows]
    previous=nmod_poly([1],P)
    sign=1
    for j in range(len(rows)-1):
        i=next(i for i in range(j,len(rows)) if rows[i][j])
        if i!=j:
            rows[i],rows[j]=rows[j],rows[i]
            sign=-sign
        pivot=rows[j][j]
        for i in range(j+1,len(rows)):
            for z in range(j+1,len(rows)):
                q,rem=divmod(pivot*rows[i][z]-rows[i][j]*rows[j][z],previous)
                assert not rem
                rows[i][z]=q
        previous=pivot
    return sign*rows[-1][-1]


def sample(M):
    rows=[]
    for row in M:
        values=[]
        for f in row:
            cs=[0]*(1+int(f.degrees()[3]))
            for (s,a,c,k),q in f.to_dict().items():
                cs[k]+=pow(3,int(s),P)*pow(5,int(a),P)*pow(7,int(c),P)*int(q.p)*pow(int(q.q),-1,P)
            values.append(nmod_poly([v%P for v in cs],P))
        rows.append(values)
    k=nmod_poly([0,1],P)
    polynomials=[]
    for indices in ANCHORS:
        h,rem=divmod(determinant([rows[i] for i in indices]),(k*k-1)**12)
        assert not rem
        polynomials.append(h)
    f,g=polynomials
    assert (f.degree(),g.degree(),int(f.resultant(g)))==(15,14,62998)
    # The formal upper degree of the second polynomial can be padded: f keeps its degree.
    assert (48-9)-24==15
    print('PASS n=B: H and gamma_2 units; a nonzero parent eliminant for all k, sample resultant 62998')



def determinant_dp(rows):
    # Laplace expansion with one stored subdeterminant for each column set.
    # Sorting rows changes only a sign, which has no effect on the common factors.
    rows=sorted(rows,key=lambda r:-sum(map(len,r)))
    cache={0:PAR.constant(1)}
    for row in rows:
        following={}
        for mask,minor in cache.items():
            for j,f in enumerate(row):
                if mask&(1<<j) or not f:
                    continue
                assert len(minor)*len(f)<=1000000
                term=minor*f
                if (mask>>(j+1)).bit_count()%2:
                    term=-term
                key=mask|(1<<j)
                following[key]=following.get(key,PAR.constant(0))+term
                assert len(following[key])<100000
        cache=following
    return next(iter(cache.values()))


def vertical(M):
    s,a,c=PAR.gens()
    H=s*a**3+a*c+1
    gates=(s,s-1,s+1,a,a-1,a+1,a*a+1,a*a+a+1,H)
    def strip(vector):
        common=vector[0]
        for f in vector[1:]:
            common=common.gcd(f)
        dest=list(vector)
        for g in gates:
            while not common%g:
                common//=g
                dest=[p//g for p in dest]
        return dest
    vals=[[PAR.from_dict({ex[:3]:q for ex,q in f.to_dict().items() if not ex[3]}) for f in row] for row in M]
    polys=[]
    for indices in ANCHORS:
        rows=[strip(vals[i]) for i in indices]
        rows=list(zip(*(strip(col) for col in zip(*rows))))
        f,=strip([determinant_dp(rows)])
        polys.append(f)
    assert [len(f) for f in polys]==[1643,2068]
    assert polys[0].gcd(polys[1])==(s+a+c)**2*(s*a+c+1)**2

    # The following projective kernel points on the remaining two divisors
    # have x0=1 and b=0. PAR's third variable now denotes k.
    directions=[
        (-s-a,1-s*s,s+a,3*s*a+2*s+2*a**3+a*a,-2*s*a-2*a*a),
        (-s*a-1,1-s,PAR.constant(1),s*a*a+3*s*a+s+a*a+a+1,-2*s*a-2*a),
    ]
    for cvalue,num,den,wnum,wden in directions:
        power=[cvalue**j for j in range(4)]
        def substitute(f):
            coeffs=[{} for _ in power]
            for (i,j,l,k),q in f.to_dict().items():
                coeffs[l][i,j,k]=q
            return sum((PAR.from_dict(dd)*g for dd,g in zip(coeffs,power)),PAR.constant(0))
        rows=[[substitute(f) for f in row] for row in M]
        for row in rows:
            ordinary=row[4]*num*num+row[7]*num*den+row[8]*den*den
            mixed=(row[3]*num+row[6]*den)*den
            assert ordinary*wden+mixed*wnum==0
        rank_minor=[]
        for row in rows[:8]:
            values=[]
            for f in row[:8]:
                q=f(3,5,7)
                values.append(int(q.p)*pow(int(q.q),-1,P)%P)
            rank_minor.append(values)
        assert nmod_mat(rank_minor,P).det()
    print('PASS k=0 content and two projective boundary kernels: entire n=B parent dimension at most two')

def check():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    M=sources()
    boundary(M)
    sample(M)
    vertical(M)
    signal.alarm(0)


if __name__=='__main__':
    check()
