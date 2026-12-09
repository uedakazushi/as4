"""Show that the constant and first jet columns have rank two at every physical base."""
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from math import gcd, lcm, prod
import gzip
import json
import resource
import signal

from flint import fmpq, fmpq_mpoly_ctx

import verify_first_I_qplus_direct269_ray as jet


def original_matrix():
    assert sha256((jet.ROOT/jet.CERT).read_bytes()).hexdigest()==jet.DIGEST
    packet=jet.archive(jet.CERT)['fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference']
    rows=packet['actual_h_one_all15_original_quadratics']
    s,r,Z,v,k = jet.RING.gens()
    S=s+1;beta=S*(1+v);tau=Z-r*S;mixed=(Z-beta/2,jet.one)
    L=jet.fraction((r-1)*S*r*(v-1)-2*(s-r)*tau*v,2*tau*v*(s-1))
    A=[r*(s*s-1)-(s-r**h)*Z for h in (1,2)]
    units=[s,s-1,s+1,r,r-1,r+1,v,v+1,v-1,tau,L[0],s-r,s-r*r,*A]
    a0,a1=jet.row_jet(rows[0],mixed,beta,L)
    assert a0[1][0]==a0[1][1] and not a1[1][0]
    C=fmpq_mpoly_ctx.get(('y','z','T','k'))
    def convert(poly):
        assert not poly or poly.degrees()[3]==0
        return C.from_dict({g[:3]+g[4:]:c for g,c in poly.to_dict().items()})
    # A rank-one pair of jets implies w(v) = lambda * v * (u/v).
    out=[]
    for idx in jet.QUADRATICS:
        a,b=jet.row_jet(rows[idx],mixed,beta,L)
        c=jet.add(a[0],jet.multiply(jet.negate(a0[0]),a[1]))
        d=jet.add(jet.add(b[0],jet.multiply(jet.negate(a1[0]),a[1])),jet.multiply(jet.negate(a0[0]),b[1]))
        assert jet.strip(c[1],units).is_constant() and jet.strip(d[1],units).is_constant()
        u,w=c[0]*d[1],d[0]*c[1];g=u.gcd(w)
        assert jet.strip(g,units).is_constant()
        u,w=u//g,w//g
        assert u and not u%v and w.degrees()[3]==3
        out.append([convert(u//v)]+[convert(jet.coefficient(w,3,h))for h in range(4)])
    return out

def clear(poly,idx,N,D,d):
    C=poly.context()
    grouped=[{}for i in range(d+1)]
    for g,c in poly.to_dict().items():grouped[g[idx]][g[:idx]+(0,)+g[idx+1:]]=c
    return sum((C.from_dict(h)*N**i*D**(d-i)for i,h in enumerate(grouped)if h),C.constant(0))

def striprow(row,units):
    assert any(row)
    for u in units:
        while all(not h%u for h in row):row=[h//u for h in row]
    coeff=[c for g in row for c in g.coeffs()]
    cv=fmpq(lcm(*(int(c.q)for c in coeff)),gcd(*(int(c.p)for c in coeff)))
    return [z*cv for z in row]

def invariant_matrix(M):
    # Clear a single denominator per entire row, preserving its common scalar in
    # the first jet. No independent column normalizations are made here.
    C=M[0][0].context();x,a,T,k=C.gens()
    U0=[a,x,x-1,x+1,a-1,a+1,x-a,x-a*a,T]
    U1=[x,x-1,x+1,a+x,a-x,a,a-1,a*a-2*a+x*x,T,1-(a-1)*T,2*a-T*(a*a-2*a+x*x)]
    U2=[T,a-1,x-1,T+a,T+2*x-a,2*T*x+2*a*x-a*a,a-x,a,x]
    data=[]
    for row in M:
        row=striprow([g.compose(x,a,a*(x+1+2*T),k)for g in row],U0)
        ds=max(g.degrees()[0]for g in row)
        row=[clear(g,0,1+x,1-x,ds)for g in row]
        dr=max(g.degrees()[1]for g in row)
        row=striprow([clear(g,1,a+x,a-x,dr)for g in row],U1)
        for parity in (0,1):
            R=striprow([C.from_dict({g:c for g,c in h.to_dict().items()if g[0]%2==parity})for h in row],U1)
            assert all(not g[0]%2 for h in R for g in h.to_dict())
            R=[C.from_dict({(g[0]//2,)+g[1:]:c for g,c in h.to_dict().items()})for h in R]
            d=max(2*g[0]+g[1]-g[2] for h in R for g in h.to_dict())
            A=[]
            for h in R:
                val=C.constant(0)
                for (p,q,j,e),c in h.to_dict().items():
                    val+=c*(T+a)**(p+q)*(T+2*x-a)**p*T**(d-2*p-q+j)*k**e
                A.append(val)
            data.append(striprow(A,U2))
    # Each of the four phase-power columns retains the very same multiplier.
    for cols in [(0,),(1,2,3,4)]:
        for u in U2:
            while all(not h[j]%u for h in data for j in cols):
                for h in data:
                    for j in cols:h[j]//=u
    return data,U2

def all_minors(M,U):
    C=M[0][0].context()
    k=C.gens()[-1];field=k*k+2*k-1
    @lru_cache(None)
    def det(R,J):
        if not J:return C.constant(1)
        return sum((-1)**h*M[R[0]][j]*det(R[1:],J[:h]+J[h+1:])for h,j in enumerate(J))%field
    # Even and odd rows from original necessities 1, 2, 4 suffice.
    ids=(0,1,2,3,6,7)
    polys=[striprow([det(I,tuple(range(5)))],U)[0]for I in combinations(ids,5)]
    for I,chosen in [((0,1,6,7),(0,1,2)),((0,1,2,3),(0,1)),((0,1,2,6),(0,))]:
        ker=[(-1)**j*det(I,tuple(h for h in range(5)if h!=j))for j in range(5)]
        # All coordinatewise-common removable factors are proved units.
        div=ker[0]
        for z in ker[1:]:div=div.gcd(z)
        assert striprow([div],U)[0].is_constant()
        ker=[h//div for h in ker]
        hs=[ker[2]**2-ker[1]*ker[3],ker[3]**2-ker[2]*ker[4],ker[1]*ker[4]-ker[2]*ker[3]]
        polys.extend(striprow([hs[j]%field],U)[0]for j in chosen)
    return polys

def verify():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2))
    source = original_matrix()
    rows,units = invariant_matrix(source)
    equations = all_minors(rows,units)
    with gzip.open(jet.ROOT/"certificates/first_I_qplus_direct274_rank_two.json.gz","rt") as handle:
        proof = json.load(handle)
    ring = equations[0].context()
    y,z,T,k = ring.gens()
    assert proof["variables"] == ["y","z","T"] and proof["coefficient_basis"] == ["1","k"]
    assert proof["target_exponents"] == [2,0,0,5,0,3,0,2,0]
    delta = 2*T*y+2*z*y-z*z
    target = T**2*(T+z)**5*delta**3*z**2
    assert target == prod(u**e for u,e in zip(units,proof["target_exponents"]))
    denominator = int(proof["denominator_hex"],16)
    assert denominator > 0 and denominator.bit_length() == 14294
    weights = [ring.from_dict({tuple(g):int(c,16) for g,c in terms})
               for terms in proof["integer_weights"]]
    assert len(weights)==len(equations)==12 and sum(map(len,weights))==4774
    products = [a*b for a,b in zip(weights,equations)]
    error = sum(products)-denominator*target
    assert not error % (k*k+2*k-1)
    checked = weights+equations+products+[error]
    assert max(sum(g[:3]) for h in checked for g in h.to_dict()) <= 28
    assert max(max(abs(int(c.p)).bit_length(),int(c.q).bit_length())
               for h in checked for c in h.coeffs()) <= 40000
    print("PASS two independent ray-jet columns at every physical parent, exact degree-28 unit identity.")


if __name__ == "__main__":
    verify()
