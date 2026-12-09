"""Check two positive k-linear unit identities for b=S, s=r or s=r^2."""
import gzip
import hashlib
import json
from math import gcd, lcm
from pathlib import Path

from flint import fmpq, fmpq_mpoly, fmpq_mpoly_ctx

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ('first_I_diagonal_qplus_h_one_closed_H_b_equals_s_plus_one_all_AS_empty_'
          'actual_J_original_n_graph_twelve_QQ_unit_global_closed_H_phase_unit.json.gz')
WEIGHTS = 'first_I_diagonal_b_equals_S_two_parent_boundaries.json.gz'
C = fmpq_mpoly_ctx.get(('s','r','l','k','X','Y'))
s,r,l,k,X,Y = C.gens()
ZERO = C.constant(0)
ONE = C.constant(1)
MINPOLY = k**2+2*k-1
J_FACTOR = l*r+(r-1)**2*(r+1)
H = (s-r)*(s-r**2)+s*r*l
PARENT_UNITS = (s, s-1, s+1, r, r-1, r+1, r**2+1, r**2+r+1, l, J_FACTOR, H)
BOUNDARY_UNITS = (r, r-1, r+1, l, r**2+1, r**2+r+1, J_FACTOR)
MONOMIALS = ((0,0), (1,0), (2,0), (0,1), (1,1))


def checked(poly):
    assert len(poly) <= 100000
    for m,c in poly.to_dict().items():
        assert max(m) <= 100 and 2*m[0]+m[1]+m[2] <= 100 and m[1]+m[2] <= 100
        assert max(int(abs(c.numerator)).bit_length(), int(c.denominator).bit_length()) <= 40000
    return poly


def reduced(poly):
    q,h = divmod(checked(poly), MINPOLY)
    assert checked(q*MINPOLY)+h == poly
    return h


def exact(num, den):
    q,h = divmod(num,den)
    assert not h and checked(q*den) == num
    return q


def n_graph(terms):
    max_n = max(a[0] for a,_ in terms)
    numerator = ZERO
    for n in range(max_n+1):
        block = C.from_dict({(a[1], a[2]+max_n-n, a[3], a[4], 0, 0): fmpq(c)
                             for a,c in terms if a[0]==n})
        numerator += checked(block*(r*r+r+1)**n)
    return numerator, r**max_n


def coefficient(poly, index, degree):
    return C.from_dict({tuple(0 if j==index else e for j,e in enumerate(m)): c
                        for m,c in poly.to_dict().items() if m[index]==degree})


def original_rows(data):
    rows = []
    for row in data:
        total, denominator = ZERO, ONE
        for (i,j,b),encoded in row:
            assert not encoded['imag']
            n,u = n_graph(encoded['real'])
            d,v = n_graph(encoded['den'])
            term,den = checked(X**i*Y**j*(s+1)**b*n*v), checked(d*u)
            common = denominator.gcd(den)
            total = checked(total*exact(den,common) + term*exact(denominator,common))
            denominator = checked(denominator*exact(den,common))
        # All original denominators stay invertible after substitution.
        residue = denominator
        for unit in (s-1,s+1,r):
            while not residue%unit:
                residue=exact(residue,unit)
        assert residue and residue.is_constant()
        total = exact(total,total.gcd(denominator))
        coefficients = [coefficient(coefficient(total,4,i),5,j) for i,j in MONOMIALS]
        assert total == sum((v*X**i*Y**j for v,(i,j) in zip(coefficients,MONOMIALS)),ZERO)
        rows.append(coefficients)
    return rows


def normalize(row, units):
    row = [reduced(h) for h in row]
    values = [h for h in row if h]
    if not values:
        return row
    content = values[0]
    for value in values[1:]:
        content = content.gcd(value)
    for unit in units:
        while not content%unit:
            row = [exact(value,unit) for value in row]
            content = exact(content,unit)
    coeffs = [c for value in row for c in value.coeffs()]
    den = lcm(*(int(c.denominator) for c in coeffs))
    num = gcd(*(int(abs(c)*den) for c in coeffs))
    return [checked(value*den/num) for value in row]


def combine(a,b,u,v):
    return normalize([checked(u*x)-checked(v*y) for x,y in zip(a,b)], PARENT_UNITS)


def quadratics(data):
    rows = original_rows(data)
    main = [combine(row,rows[0],rows[0][3],row[3]) for row in rows[1:]]
    pivot = combine(main[3],main[2],1,4*s+2)
    assert pivot[4] == 8*(3*k-1)*l*(s-1)*(s+1)*r**4
    result = [combine(main[0],main[i],1,sign) for i,sign in ((1,-1),(2,1),(4,-1))]
    for i in (0,5,6,7,8,9,10,11,12,13):
        common = main[i][4].gcd(pivot[4])
        result.append(combine(main[i],pivot,exact(pivot[4],common),exact(main[i][4],common)))
    assert all(not a[3] and not a[4] for a in result)
    return [sum((v*X**i for i,v in enumerate(row[:3])), ZERO) for row in result]


def verify():
    raw = (ROOT/'certificates'/SOURCE).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == 'a79332512994b3fe47903ee5e13a3e9c497b99838a6d8db409c3d2c63276de0c'
    data = json.loads(gzip.decompress(raw))['fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference']
    assert data['all_general_actual_J_difference_coefficients_and_closed_b_n_necessity_exact']
    sources = quadratics(data['actual_h_one_all15_original_quadratics'])
    weights = json.loads(gzip.decompress((ROOT/'certificates'/WEIGHTS).read_bytes()))
    for d in (1,2):
        normalized = []
        for g in sources:
            q = normalize([checked(g.compose(r**d,r,l,k,X,Y,ctx=C))], BOUNDARY_UNITS)[0]
            if q and q not in normalized and -q not in normalized:
                normalized.append(q)
        wts = [fmpq_mpoly(t,C) for t in weights[str(d)]]
        assert len(normalized)==len(wts)==13
        terms = [checked(w*g) for w,g in zip(wts,normalized)]
        assert sum(map(len, terms+normalized+wts)) < 100000
        target = ((r**d+1)*J_FACTOR)**2
        quotient, remainder = divmod(checked(sum(terms,ZERO)-target),MINPOLY)
        assert not remainder and checked(quotient*MINPOLY)+target==sum(terms,ZERO)
        print(f'PASS b=S, s=r^{d}: {sum(map(len,wts))} weight terms, exact known-unit square')


if __name__=='__main__':
    verify()
