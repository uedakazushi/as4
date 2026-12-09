"""Exclude three reciprocal coefficient sections of the original additive parent table."""
from functools import reduce
from itertools import combinations

from flint import fmpq_mpoly_ctx
import first_I_ex313_additive_parent_table as native


C = fmpq_mpoly_ctx.get(('t','k','d'))
t,k,d = C.gens()
one,zero = C.constant(1),C.constant(0)


def specialize(f,section):
    # t is the free base coordinate. Multiply by t^deg_H on H=1/s.
    degree = f.degrees()[1]
    terms = {}
    for (i,j,b,c),v in f.to_dict().items():
        if section == 's=-1':
            key,sign = (j,b,c),(-1)**i
        elif section == 'H=-1':
            key,sign = (i,b,c),(-1)**j
        else:
            key,sign = (i+degree-j,b,c),1
        terms[key] = terms.get(key,0)+sign*v
    return C.from_dict(terms)


def determinant(matrix):
    rows = [r.copy() for r in matrix]
    previous = one
    sign = 1
    for i in range(len(rows)-1):
        pivot = next((j for j in range(i,len(rows)) if rows[j][i]),None)
        if pivot is None:
            return zero
        if pivot != i:
            rows[i],rows[pivot] = rows[pivot],rows[i]
            sign = -sign
        p = rows[i][i]
        for row in rows[i+1:]:
            entry = row[i]
            for j in range(i+1,len(rows)):
                row[j] = (p*row[j]-entry*rows[i][j])/previous
        previous = p
    return sign*rows[-1][-1]


def check_section(forms,section,expected):
    gates = [t,t-1,d,k,k+1,k-1,k-2,k-3,k*k-2*k-1,t*d-1,t+1]
    gates.append(d-t if section=='sH=1' else d+1)
    s,H,K,_ = native.S.gens()
    b = native.primitive(specialize(s*K*(K-2)*(H-1)**2+H*(s-1)**2,section),gates)
    if not b.is_constant():
        gates.append(b)
    normalize = lambda f: native.primitive(f,gates)
    rows = []
    for form in forms:
        poly = normalize(specialize(form,section))
        assert poly.degrees()[2] == 4
        pieces = [{} for _ in range(5)]
        for (i,j,m),a in poly.to_dict().items():
            pieces[m][i,j,0] = a
        rows.append([C.from_dict(p) for p in pieces])

    constraints = [normalize(determinant(list(r))) for r in combinations(rows,5)]
    projected = [a.resultant(b,0) for a,b in combinations(constraints,2)]
    obstruction = normalize(reduce(lambda a,b:a.gcd(b),filter(bool,projected)))
    assert obstruction.degrees() == (0,expected,0)

    # If four rows have rank four, their cofactors give the physical Veronese point.
    # With smaller rank every cofactor is zero, so the same quadratic still vanishes.
    v = [(-1)**i*determinant([r[:i]+r[i+1:] for r in rows[:4]]) for i in range(5)]
    conic = normalize(v[0]*v[2]-v[1]**2)
    assert conic and obstruction.gcd(constraints[0].resultant(conic,0)).is_constant()


def main():
    matrix = native.table()
    gates = native.SUNITS+(native.s-native.H,)
    forms = [native.primitive(native.det3([matrix[0],matrix[1],row]),gates) for row in matrix[2:]]
    for section,degree in [('H=-1',28),('sH=1',6),('s=-1',54)]:
        check_section(forms,section,degree)
    print('PASS. H=-1, sH=1 and s=-1 are empty on the entire transverse ordinary additive chart.')


if __name__=='__main__':
    main()
