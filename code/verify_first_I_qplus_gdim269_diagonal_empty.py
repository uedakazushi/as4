#!/usr/bin/env python3
"""Exclude the entire general qplus diagonal by two exact Newton polygons and reciprocity."""
import hashlib
import math
import resource
import signal
from fractions import Fraction

from flint import fmpq, fmpz_mpoly_ctx, nmod_mpoly_ctx, nmod_poly
from first_I_reflected_regular_points import archive
from verify_first_I_qplus_gdim269_sr_projection import BASE, PINS, ROOT, SETS, max_assignment

CTX = fmpz_mpoly_ctx.get(('n', 'r', 'ell'))
N, R, L = CTX.gens()
ZERO, ONE = CTX.constant(0), CTX.constant(1)
SOURCE_SCALES = ((24, 33, 8), (24, 32, 8), (23, 31, 8))
COL_SCALES = ((2,0,0),(3,2,1),(2,0,0),(3,2,1),(2,0,0),(2,1,1),(3,3,2),(2,1,1),(2,2,2))


def scale(exponents):
    a, b, c = exponents
    return R**a*(R-1)**b*(R+1)**c


def primitive(a, b):
    content = math.gcd(int(a.content()), int(b.content()))
    return a//content, b//content


def source_matrix(rows):
    den = math.lcm(*(int(fmpq(v).denominator) for row in rows for g in row for _,v in g['real']))
    def decode(g, j):
        assert not g['imag'] and g['den'] == [[[0,0,0,0,0],'1']]
        terms = [{}, {}]
        for (i,u,v,e,h), c in g['real']:
            term = fmpq(c)*den
            assert h < 2 and term.denominator == 1
            key = i, u+v, e
            terms[h][key] = terms[h].get(key,0) + term.numerator
        out = []
        for component in terms:
            a, rem = divmod(CTX.from_dict(component), scale(COL_SCALES[j]))
            assert not rem
            out.append(a)
        return tuple(out)
    return [[decode(g,j) for j,g in enumerate(row)] for row in rows]


def scalar_determinant(rows):
    # At an integer n-slice, stream the exterior minors over Z[r,ell][k].
    minors = {0:(ONE,ZERO)}
    for row in rows:
        nxt = {}
        while minors:
            mask, (a,b) = minors.popitem()
            for j,(c,d) in enumerate(row):
                if mask & (1 << j):
                    continue
                new = mask | (1 << j)
                e,f = nxt.get(new,(ZERO,ZERO))
                bd = b*d
                x,y = a*c+bd, a*d+b*c-2*bd
                nxt[new] = (e-x,f-y) if (mask>>j).bit_count()%2 else (e+x,f+y)
        assert sum(len(a)+len(b) for a,b in nxt.values()) < 100000
        assert all(max(a.total_degree(),b.total_degree()) <= 100 for a,b in nxt.values())
        minors = nxt
    return minors[511]


def exact_forms(rows):
    matrix = source_matrix(rows)
    column_product = math.prod(scale(e) for e in COL_SCALES)
    bounds = [max_assignment([[max(ix[0] for ix,_ in g['real']) for g in rows[i]] for i in I]) for I in SETS]
    assert bounds == [16,16,19]
    samples = [[],[],[]]
    for x in range(max(bounds)+1):
        sliced = [[tuple(c.subs({'n':x}) for c in q) for q in row] for row in matrix]
        jx = L**2+(R+1)*(x-3)*L+R*x*x-(R*R+4*R+1)*x+3*(R*R+R+1)
        for i,subset in enumerate(SETS):
            if x > bounds[i]:
                continue
            divisor, rem = divmod(scale(SOURCE_SCALES[i]), column_product)
            assert not rem
            divisor *= L**4*jx**2
            value = []
            for component in scalar_determinant([sliced[j] for j in subset]):
                q, rem = divmod(component, divisor)
                assert not rem and q*divisor == component
                value.append(q)
            samples[i].append(value)
    forms = []
    for values, bound in zip(samples,bounds,strict=True):
        # D and divisor*F have n-degree <=bound.  Recover deg F<=bound-4,
        # then check all bound+1 values independently, including the last four.
        degree = bound-4
        pair = []
        for j in (0,1):
            differences = [v[j] for v in values[:degree+1]]
            result, falling = ZERO, ONE
            for t in range(degree+1):
                term, rem = divmod(differences[0], math.factorial(t))
                assert not rem
                result += term*falling
                falling *= N-t
                differences = [b-a for a,b in zip(differences,differences[1:])]
            assert all(result.subs({'n':x}) == v[j] for x,v in enumerate(values))
            pair.append(result)
        forms.append(primitive(*pair))
    return forms


def projected_form(first, second, d):
    # Interpolate the formal Sylvester determinant in z, then substitute k.
    a,b = first
    c,e = second
    h0, h1 = ZERO, ZERO
    for v in range(d+1):
        u,w = 1,0
        for j in range(d+1):
            if j != v:
                u,w = w-j*u,u-(j+2)*w
        q0,q1 = a+v*b,c+v*e
        assert q0.degrees()[2] == 6 and q1.degrees()[2] == d-6
        det = q0.resultant(q1,2)
        scalar = (-1)**(d-v)*math.comb(d,v)
        h0 += scalar*u*det
        h1 += scalar*w*det
    # The interpolant includes d!, an irrelevant nonzero numerical factor.
    h0,h1 = primitive(h0,h1)
    factors = []
    for divisor in (N*R-R**2-R-1, R, R-1, R+1):
        count = 0
        while not h0%divisor and not h1%divisor:
            h0,h1 = h0//divisor,h1//divisor
            count += 1
        factors.append(count)
    assert factors[0] == 5
    return (h0,h1), factors


def polygon(terms):
    degree = max(int(i) for i,j,l in terms)
    orders = {}
    for i,j,_ in terms:
        orders[int(i)] = min(orders.get(int(i),int(j)),int(j))
    hull = []
    for x,y in sorted(orders.items()):
        while len(hull)>1:
            a,b = hull[-2]
            c,d = hull[-1]
            if (y-d)*(c-a) > (d-b)*(x-c):
                break
            hull.pop()
        hull.append((x,y))
    assert hull[0][0] == 0 and hull[-1][0] == degree
    slopes = [(Fraction(v-z,x-u),x-u) for (u,v),(x,z) in zip(hull,hull[1:])]
    return degree, orders[degree], slopes


def boundary_order(forms, boundary):
    polygons = []
    for pair in forms:
        d,e,_ = pair[0].degrees()
        assert pair[1].degrees() == (d,e,0)
        terms = set()
        for q in pair:
            if boundary == 'one':
                terms.update(q.compose(N+3,R+1,L).to_dict())
            elif boundary == 'zero':
                terms.update((d-i,j,h) for i,j,h in q.to_dict())
            else:
                terms.update((i,e-j,h) for i,j,h in q.to_dict())
        polygons.append(polygon(terms))
    (d,a,p),(e,b,q) = polygons
    return a*e+b*d+sum(min(x,y)*i*j for x,i in p for y,j in q)


def verify():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    signal.alarm(120)
    assert hashlib.sha256((ROOT/BASE).read_bytes()).hexdigest() == PINS[BASE]
    packet = archive(BASE)['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    first, second, third = exact_forms(packet['actual_original_physical_closed_Q'])
    assert [v[0].degrees() for v in (first,second,third)] == [(5,11,6),(6,12,6),(8,17,9)]
    signal.alarm(120)
    f, ex = projected_form(first,second,12)
    signal.alarm(120)
    g, ey = projected_form(first,third,15)
    assert ex == [5,3,0,1] and ey == [5,5,0,0]
    assert (f[0].degrees(),g[0].degrees()) == ((31,82,0),(53,122,0))
    signal.alarm(120)
    assert [boundary_order((f,g), position) for position in ('zero','one','infinity')] == [1191,1150,1105]
    assert 82*53 + 122*31 - 1105 - 1191 - 1150 == 4682
    prime,kval = 65537,4079
    assert (kval*kval + 2*kval-1) % prime == 0
    ctx = nmod_mpoly_ctx.get(('n','r'),prime)
    def reduce(pair):
        a,b = pair
        return ctx.from_dict({(i,j):int(c)%prime for (i,j,_),c in (a+kval*b).to_dict().items()})
    red = reduce(f).resultant(reduce(g),0)
    terms = red.to_dict()
    x = nmod_poly([0,1],prime)
    h = nmod_poly([int(terms.get((0,i),0)) for i in range(red.degrees()[1]+1)],prime)
    q, rem = divmod(h, x**1191*(x-1)**1150)
    assert not rem and q.degree()==4682 and q[0] and q.leading_coefficient()
    assert q.gcd(q.reverse(degree=4682)).degree()==0
    print(f'PASS full general qplus diagonal exclusion, native F degrees 6,6,9, boundary orders 1191,1150,1105, reciprocal gcd 0 at degree {q.degree()} modulo {prime}')


if __name__ == '__main__':
    verify()
