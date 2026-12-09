"""Blow up the coalesced boundary on s=r^2; also project sr=1."""
import hashlib
import resource
import signal

from flint import nmod_mpoly_ctx, nmod_poly

from first_I_reflected_regular_points import ROOT, archive
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient
from verify_first_I_qplus_gdim269_sr_projection import BASE, PINS, SETS, determinant


from verify_first_I_qplus_diagonal_parent_curve import primitive


def square_arc(c, matrix, curved, slope):
    ranks = [2,5,8] if curved else [2,8]
    a = c.a
    t, s, r, ell, k = a.C.gens()
    def arc(poly, degree, ell_degree):
        terms = {}
        for (h,j,v,e,i),z in poly.to_dict().items():
            m = h,2*j+v,e,i
            terms[m] = terms.get(m,0)+z
        total = a.z
        for (h,v,e,i),z in terms.items():
            if not z:
                continue
            angular = (slope*(r+1)*t-r)**e*(r+1)**(ell_degree-e) if curved else slope**e
            total = a.bound(total+z*(r*r+r+1+r*t)**h*r**(v+degree-h)*t**e*k**i*angular)
        return total

    rows = []
    for row in matrix:
        degree = max(int(f.degrees()[0]) for f in row)
        ell_degree = max(int(f.degrees()[3]) for f in row)
        rows.append([arc(f,degree,ell_degree) for f in row])
    cols = list(map(list,zip(*rows)))
    def constant(v):
        return coefficient(a,v,0,0)

    for rank in ranks:
        available, free = list(range(15)), list(range(9))
        for _ in range(9):
            choices = [(len(z),i,j) for i in available for j in free if (z:=constant(cols[j][i]))]
            if not choices:
                break
            _,i,j = min(choices)
            available.remove(i)
            free.remove(j)
            pivot = constant(cols[j][i])
            for h in free:
                other = constant(cols[h][i])
                if not other:
                    continue
                g = pivot.gcd(other)
                u,v = pivot//g,other//g
                assert a.pmul(u,g)==pivot and a.pmul(v,g)==other
                col = [c.red(a.bound(a.pmul(u,x)-a.pmul(v,y))) for x,y in zip(cols[h],cols[j])]
                # Normalize by a unit of K(r)[[t]]. Retain every common t power.
                exponent = min(m[0] for z in col for m in z.to_dict())
                cols[h] = [a.bound(z*t**exponent) for z in primitive(a,col)]
        assert len(free)==9-rank
        for j in free:
            assert all(not constant(z) for z in cols[j])
            cols[j] = [a.bound(z//t) for z in cols[j]]
        assert sum(len(v) for col in cols for v in col) < 100000
    assert sum(9-i for i in ranks)==(12 if curved else 8)
    N = r*r+r+1+r*t
    den = r+1 if curved else a.o
    L = t*(slope*(r+1)*t-r) if curved else slope*t
    J = r*N*N*den**2+(r+1)*(N-3*r)*r*L*den+L*L*r*r
    J -= (r*r+4*r+1)*N*r*den**2-3*(r*r+r+1)*r*r*den**2
    assert not constant(J)
    if curved:
        assert not coefficient(a,J,0,1) and coefficient(a,J,0,2)
    else:
        assert coefficient(a,J,0,1)


def sample(matrix, exponent):
    p,kv,r0 = 65537,4079,13
    s0 = pow(r0,exponent,p)
    ctx = nmod_mpoly_ctx.get(('n','l'),p)
    n,l = ctx.gens()
    def at(g):
        d = {}
        for (i,j,h,e,z),v in g.to_dict().items():
            c = int(v.numerator)*pow(int(v.denominator),-1,p)*pow(s0,j,p)*pow(r0,h,p)*kv**z
            d[i,e] = (d.get((i,e),0)+c)%p
        return ctx.from_dict(d)
    m = [[at(g) for g in row] for row in matrix]
    J = l*l+(r0+1)*(n-3)*l+r0*n*n-(r0*r0+4*r0+1)*n+3*(r0*r0+r0+1)
    F = []
    for I in SETS:
        d = determinant([m[i] for i in I],ctx)
        q,rem = divmod(d,l*l*J**2)
        assert not rem and l*l*J**2*q==d
        F.append(q)
    assert [q.degrees()[1] for q in F]==[8,8,11]
    A = (1+r0+pow(r0,-1,p))%p
    B = (1+s0*pow(r0,-1,p)+r0*pow(s0,-1,p))%p
    x = nmod_poly([0,1],p)
    square = exponent==2
    assert (A==B)==square
    gate = (x-A)**20 if square else (x-A)**4*(x-B)**4
    projections = []
    for f in F[1:]:
        g = F[0].resultant(f,1)
        d = g.to_dict()
        z = nmod_poly([int(d.get((i,0),0)) for i in range(int(g.degrees()[0])+1)],p)
        quotient,rem = divmod(z,gate)
        assert not rem
        projections.append(quotient)
    u,v = projections
    assert u.degree()==64-gate.degree() and v.degree()==96-gate.degree()
    value = int(u.resultant(v))*pow(int(u.leading_coefficient()),104-gate.degree()-v.degree(),p)%p
    assert value==(7279 if square else 34655)
    if not square:
        # n=A is globally forbidden by M; use the sextics for n=B.
        beta = (-(s0-r0)*(s0-r0*r0)*pow(s0*r0,-1,p))%p
        pair = []
        for f in F[:2]:
            co = f.subs({'n':B}).to_dict()
            z = nmod_poly([int(co.get((0,j),0)) for j in range(9)],p)
            g,rem = divmod(z,(x-beta)**2)
            assert not rem and g.degree()==6
            pair.append(g)
        assert int(pair[0].resultant(pair[1]))==43971
    return value


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    assert hashlib.sha256((ROOT/BASE).read_bytes()).hexdigest()==PINS[BASE]
    source = archive(BASE)['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    c = Closed()
    matrix = []
    for row in source['actual_original_physical_closed_Q']:
        rr = [c.a.decode(v) for v in row]
        assert all(d==c.a.o for _,d in rr)
        matrix.append([g for g,_ in rr])
    for slope in (1,2,3,4):
        square_arc(c,matrix,False,slope)
    for slope in (1,2):
        square_arc(c,matrix,True,slope)
    assert (sample(matrix,2),sample(matrix,-1))==(7279,34655)
    print('PASS square and reciprocal loci have finitely many r, by contact 20 and nonzero formal resultants')


if __name__=='__main__':
    main()
