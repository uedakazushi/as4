"""Exact modular certificates for QQ irreducibility and original closed ranks.

A nonzero integer polynomial minor at a root of f mod p proves f does
not divide that minor. Together with QQ irreducibility, this is a rank
lower bound at EVERY characteristic-zero root of f.
"""
import itertools,math
from flint import fmpz,fmpz_poly,nmod_poly,nmod_mat


def monomials(n,d):
    return [tuple(word.count(j)for j in range(n))for word in itertools.combinations_with_replacement(range(n),d)]


def prime_divisors(n):
    answer=[];d=2
    while d*d<=n:
        if n%d==0:
            answer.append(d)
            while n%d==0:n//=d
        d+=1
    if n>1:answer.append(n)
    return answer


def irreducible_mod_prime(g):
    n=g.degree();assert n>=1 and g.leading_coefficient()==1
    if n==1:return
    p=g.modulus();x=nmod_poly([0,1],p);y=x%g;checks={n//q for q in prime_divisors(n)}
    for k in range(1,n+1):
        y=y.pow_mod(p,g)
        if k in checks:assert (y-x).gcd(g).degree()==0,'Rabin gcd'
    assert y==x%g,'Rabin Frobenius identity'


def irreducible_QQ(f,records):
    n=f.degree();assert n>=1 and math.gcd(*(abs(int(c))for c in f.coeffs()))==1 and f.leading_coefficient()>0
    if n==1:assert not records;return {'degree':1,'primes':[],'remaining_factor_degrees':[0,1]}
    possible=(1<<(n+1))-1;used=[]
    assert 1<=len(records)<=16
    for row in records:
        p=row['prime'];assert p not in used and fmpz(p).is_prime();used.append(p);fp=nmod_poly([int(c)%p for c in f.coeffs()],p);assert fp.degree()==n and fp.gcd(fp.derivative()).degree()==0
        product=nmod_poly([row['leading_constant']],p);bits=1
        for literal,e in row['factors']:
            g=nmod_poly(literal,p);assert e==1;irreducible_mod_prime(g);product*=g;bits|=bits<<g.degree()
        assert product==fp,'modular factor product';possible&=bits
    assert possible==1|(1<<n),'rational factor degree not excluded'
    return {'degree':n,'primes':used,'remaining_factor_degrees':[0,n]}


def source_matrix(Q,Pf,mons,mons2,p,t):
    where={m:j for j,m in enumerate(mons)};rows=[]
    for q in Pf:rows.append({where[m]:int(c.num(t))%p for m,c in q.items()})
    for q in Q:
        evaluated=[(m,int(c.num(t))%p)for m,c in q.items()]
        for shift in mons2:rows.append({where[tuple(a+b for a,b in zip(m,shift))]:c for m,c in evaluated})
    assert len(rows)==1170
    return nmod_mat([[row.get(j,0)for row in rows]for j in range(495)],p)


def boundary_matrix(M,mons,ell_terms,p):
    # Only the unimodular coordinates ell=z8 or ell=z8+z0 are needed.
    assert ell_terms in[[[8,1]],[[8,1],[0,1]]]
    if len(ell_terms)==1:return nmod_mat([[M[i,j]for j in range(1170)]for i,m in enumerate(mons)if not m[8]],p)
    bm=monomials(8,4);where={m:j for j,m in enumerate(bm)};restriction=nmod_mat(330,495,p)
    for col,m in enumerate(mons):
        image=list(m[:8]);image[0]+=m[8];restriction[where[tuple(image)],col]=(-1)**m[8]%p
    return restriction*M
