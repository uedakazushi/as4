"""Exact jets on s=r and elimination of its generic parameter r."""
import hashlib
import resource
import signal

from flint import fmpq, nmod_mpoly_ctx, nmod_poly

from first_I_reflected_regular_points import ROOT, archive
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient
from verify_first_I_qplus_gdim269_sr_projection import BASE, PINS, SETS, determinant


def primitive(a, row):
    """Remove common rational polynomial content in the two k components."""
    content = a.z
    for entry in row:
        for j in range(2):
            content = content.gcd(coefficient(a, entry, 4, j))
            if content and content.is_constant():
                break
        if content and content.is_constant():
            break
    if not content:
        return row
    first = next(v for v in row if v)
    content *= first.leading_coefficient() / content.leading_coefficient()
    result = [a.bound(v//content) for v in row]
    assert all(a.pmul(v, content) == old for v, old in zip(result, row))
    return result


def check_cross(c, matrix):
    a = c.a
    n, s, r, ell, k = a.C.gens()

    def restriction(poly):
        terms = {}
        for (i,j,h,e,t), scalar in poly.to_dict().items():
            if not e:
                m = (i,0,j+h,0,t)
                terms[m] = terms.get(m,0)+scalar
        return a.bound(a.C.from_dict(terms))

    def apply_kernel(row):
        x = 1-r
        return [a.bound(row[3]*x+row[6]), a.bound(row[4]*x*x+row[7]*x+row[8])]

    augmented = []
    for row in matrix:
        at = [restriction(g) for g in row]
        assert not any(apply_kernel(at))
        rhs = []
        for var in ('s','l'):
            rhs.extend(apply_kernel([restriction(g.derivative(var)) for g in row]))
        augmented.append(primitive(a, [at[j] for j in (0,1,2,3,4,5,7)]+rhs))

    for i in range(7):
        _,owner,pivot = min((len(augmented[h][j]),h,j) for h in range(i,15)
                            for j in range(i,7) if augmented[h][j])
        augmented[i],augmented[owner] = augmented[owner],augmented[i]
        for row in augmented:
            row[i],row[pivot] = row[pivot],row[i]
        lead = augmented[i][i]
        for h in range(i+1,15):
            other = augmented[h][i]
            if not other:
                continue
            g = lead.gcd(other)
            u,v = lead//g,other//g
            assert a.pmul(u,g)==lead and a.pmul(v,g)==other
            augmented[h] = primitive(a, [a.z]*(i+1)+[
                c.red(a.bound(a.pmul(u,p)-a.pmul(v,q)))
                for p,q in zip(augmented[h][i+1:],augmented[i][i+1:])])
        assert sum(len(v) for row in augmented for v in row) < 100000
    assert all(not v for row in augmented[7:] for v in row)


def check_arc(c, matrix, power, sign, ranks):
    a = c.a
    t, s, r, ell, k = a.C.gens()
    def arc(poly, degree):
        terms = {}
        for (h,j,v,e,i),z in poly.to_dict().items():
            m = h,j+v,e,i
            terms[m] = terms.get(m,0)+z
        return a.bound(sum((z*(r*r+r+1+r*t)**h*r**(v+degree-h)*sign**e*t**(power*e)*k**i
                            for (h,v,e,i),z in terms.items() if z), a.z))

    rows = []
    for row in matrix:
        degree = max(int(f.degrees()[0]) for f in row)
        rows.append([arc(f,degree) for f in row])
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
    # The previously divided row-wise r powers are all nonzero in K(r).
    assert sum(9-i for i in ranks)==(8 if power==1 else 13)
    N = (r*r+r+1+r*t)
    L = sign*t**power
    J = r*N*N+(r+1)*(N-3*r)*r*L+L*L*r*r-(r*r+4*r+1)*N*r+3*(r*r+r+1)*r*r
    assert not constant(J) and coefficient(a,J,0,1)


def projected_sample(matrix):
    p, kval, r0 = 65537, 4079, 13
    assert (kval*kval+2*kval-1)%p==0
    ctx = nmod_mpoly_ctx.get(('n','l'),p)
    N,L = ctx.gens()
    J = L*L+(r0+1)*(N-3)*L+r0*N*N-(r0*r0+4*r0+1)*N+3*(r0*r0+r0+1)
    def at(g):
        d = {}
        for (i,j,h,e,z),v in g.to_dict().items():
            value = int(v.numerator)*pow(int(v.denominator),-1,p)
            d[i,e] = (d.get((i,e),0)+value*pow(r0,j+h,p)*kval**z)%p
        return ctx.from_dict(d)
    m = [[at(g) for g in row] for row in matrix]
    forms = []
    for subset in SETS:
        det = determinant([m[i] for i in subset],ctx)
        q, rem = divmod(det,L**4*J**2)
        assert not rem and q*L**4*J**2==det
        forms.append(q)
    assert [q.degrees()[1] for q in forms]==[6,6,9]
    A = (1+r0+pow(r0,-1,p))%p
    x = nmod_poly([0,1],p)
    residual = []
    for f in forms[1:]:
        g = forms[0].resultant(f,1)
        d = g.to_dict()
        z = nmod_poly([int(d.get((i,0),0)) for i in range(int(g.degrees()[0])+1)],p)
        q,rem = divmod(z,(x-A)**5)
        assert not rem
        residual.append(q)
    f,g = residual
    assert (f.degree(),g.degree())==(31,53)
    value = int(f.resultant(g))*pow(int(f.leading_coefficient()),61-53,p)%p
    assert value!=0
    return value


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    assert hashlib.sha256((ROOT/BASE).read_bytes()).hexdigest()==PINS[BASE]
    source = archive(BASE)['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    c = Closed()
    a = c.a
    matrix = []
    for row in source['actual_original_physical_closed_Q']:
        entries = [a.decode(v) for v in row]
        assert all(d==a.o for _,d in entries)
        matrix.append([v for v,_ in entries])
    assert len(matrix)==15 and all(len(row)==9 for row in matrix)
    check_cross(c,matrix)
    check_arc(c,matrix,1,1,[2,8])
    check_arc(c,matrix,1,-1,[2,8])
    check_arc(c,matrix,2,1,[2,5,7])
    residue = projected_sample(matrix)
    print(f'PASS diagonal parent finite r projection, cross and three arc jets, resultant {residue}')


if __name__=='__main__':
    main()
