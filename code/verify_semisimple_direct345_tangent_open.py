"""Uniform rank and right-ideal certificates for the invertible tangent pencil."""
from itertools import combinations, product
from functools import lru_cache

import sympy as sp
from sympy.polys.agca.extensions import MonogenicFiniteExtension
from sympy.polys.matrices import DomainMatrix

from verify_semisimple_direct345_tangent_filtration_obstruction import build_relations
from verify_semisimple_direct348_diagonal_secant_filtration import compressed

t = sp.Symbol("t")
ring = sp.QQ.poly_ring(t)


def polynomial_rows(matrix, excluded=None):
    """Clear each row, checking allowed fibers when its rank must be preserved."""
    rows = []
    for row in matrix.tolist():
        fractions = [sp.cancel(value).as_numer_denom() for value in row]
        denominator = sp.lcm([d for _, d in fractions])
        if excluded is not None:
            for factor, _ in sp.factor_list(denominator)[1]:
                assert sp.rem(excluded, factor, t) == 0
        rows.append([sp.cancel(n * denominator / d) for n, d in fractions])
    return sp.Matrix(rows) if rows else sp.zeros(0, matrix.cols)


def domain(matrix):
    return DomainMatrix.from_Matrix(matrix).convert_to(ring)


def pivots_mod(matrix, factor):
    """Row/column pivot indices over QQ[t]/(factor), using fraction-free row steps."""
    field = MonogenicFiniteExtension(sp.Poly(factor, t, domain=sp.QQ))
    rows = [[field.convert(v) for v in row] for row in matrix.tolist()]
    order = list(range(len(rows)))
    cols = []
    for j in range(matrix.cols):
        i = len(cols)
        k = next((k for k in range(i, len(rows)) if rows[k][j]), None)
        if k is None:
            continue
        rows[i], rows[k] = rows[k], rows[i]
        order[i], order[k] = order[k], order[i]
        for k in range(i + 1, len(rows)):
            if rows[k][j]:
                pivot, value = rows[i][j], rows[k][j]
                rows[k][j:] = [pivot * x - value * y
                               for x, y in zip(rows[k][j:], rows[i][j:])]
        cols.append(j)
    return order[:len(cols)], cols


def lower(matrix, rank, excluded):
    """A nonzero minor and exact residue-field ranks cover every admitted root."""
    if not rank:
        return
    at = DomainMatrix.from_Matrix(matrix.subs(t, 3)).to_field()
    rows = list(at.transpose().rref()[1][:rank])
    cols = list(at.extract(rows, list(range(matrix.cols))).rref()[1][:rank])
    assert len(cols) == rank
    d = domain(matrix[rows, cols]).det()
    assert d
    for factor, _ in sp.factor_list(ring.to_sympy(d))[1]:
        if sp.rem(excluded, factor, t) != 0:
            rr, _ = pivots_mod(matrix, factor)
            assert len(rr) >= rank, (matrix.shape, rank, factor, len(rr))


def verify_dual():
    b, rel = build_relations()
    rel = rel.subs(b, t)
    verify_frobenius(rel, [10,11,14,15,2,3], t*(2*t**2+1)*(t**2-1))
    print("PASS tangent dual Frobenius dimensions 1,4,6,4,1 on the admitted curve", flush=True)


def verify_frobenius(rel, piv, excluded):
    odd = [2,3,6,7,8,12,9,13]
    even = [0, 1, 4, 5, 10, 11, 14, 15]
    f = rel[even[:4], :4]
    # The RP2 flattening, expressed with its two independent odd columns.
    flat = sp.zeros(16)
    even_block = (rel[even, :4] * f.inv() * rel[even, :4].T).applyfunc(sp.cancel)
    j = sp.Matrix([[0, 1], [-1, 0]])
    odd_block = rel[odd, 4:] * j * rel[odd, 4:].T
    for ids, block in [(even, even_block), (odd, odd_block)]:
        for i, k in product(range(8), repeat=2):
            flat[ids[i], ids[k]] = block[i,k]
    for i, k, l, m in product(range(4), repeat=4):
        sign = 1 if m >= 2 else -1
        assert sp.cancel(flat[4*i+k, 4*l+m] - sign*flat[4*m+i, 4*k+l]) == 0
    pivot_det = sp.factor(rel[piv,:].det())
    for factor,_ in sp.factor_list(sp.fraction(pivot_det)[0])[1]:
        assert sp.rem(excluded,factor,t)==0
    coeff = (rel * rel[piv, :].inv()).applyfunc(sp.cancel)
    assert (flat-coeff*flat[piv,:]).applyfunc(sp.cancel) == sp.zeros(16)
    rules = [[(i,1)] + [(p,-coeff[i,j]) for j,p in enumerate(piv) if coeff[i,j]]
             for i in range(16) if i not in piv]
    m2 = [coeff[[4*i+j for i in range(4)], :] for j in range(4)]
    m3 = [flat[piv, [4*j+i for i in range(4)]] for j in range(4)]
    # No right linear radical of the top: its four first derivatives are independent.
    derivatives = sp.Matrix(4,64,lambda i,n:flat[4*i+n//16,n%16])
    for matrix, rank in [(derivatives,4),(compressed(m2,rules),20),(compressed(m3,rules),15)]:
        lower(polynomial_rows(matrix, excluded), rank, excluded)



def frame(rows):
    """Primitive Pluecker coordinates give generators even where listed points coincide."""
    size = rows.rows
    if not size:
        return sp.zeros(0,4)
    minors = {cols: rows[:,list(cols)].det().expand() for cols in combinations(range(4),size)}
    common = sp.gcd_list(list(minors.values()))
    minors = {cols:sp.cancel(v/common) for cols,v in minors.items()}
    result = []
    for subset in combinations(range(4), size-1):
        row = []
        for j in range(4):
            if j in subset:
                row.append(0)
            else:
                key = tuple(sorted((*subset,j)))
                row.append((-1)**sum(i>j for i in subset)*minors[key])
        if any(row):
            result.append(row)
    return sp.Matrix(result)


def verify_flags():
    # h^2=(b^2+1)/2. The slope t=(h-1)/(b-1) covers every allowed fiber.
    b = (2*t**2-4*t+1)/(2*t**2-1)
    h = (-2*t**2+2*t-1)/(2*t**2-1)
    a = (b*b+1)/(2*b)
    assert sp.cancel(2*h*h-b*b-1)==0
    excluded = sp.fraction(sp.factor(b*(2*b*b+1)*(b*b-1)))[0]*(2*t**2-1)
    # In the dual basis x,y,sqrt(b)z,sqrt(b)w, divide the odd columns by sqrt(b).
    B, R = build_relations()
    for i,j in product(range(4),repeat=2):
        if i>=2 and j>=2:
            R[4*i+j,:] *= B
    R = R.subs(B,b).applyfunc(sp.cancel)
    denominator = sp.lcm([v.as_numer_denom()[1] for v in R])
    assert all(sp.rem(excluded, factor, t)==0 for factor,_ in sp.factor_list(denominator)[1])
    R = (R*denominator).applyfunc(sp.cancel)
    pts = {'y':[0,1,0,0], 'w':[0,0,0,1]}
    trace = []
    for i,j in product((1,-1),repeat=2):
        q = f'Q{i},{j}'
        s = f'S{i},{j}'
        pts[q] = [1,0,i*h/b,(-i*h/b+j*(a-b))/b]
        pts[s] = [0,1,i,(i+j*h)/b]
        pts[f'P{i},{j},1'] = [1,(1+i*j*h)/b,i,j*h/b]
        pts[f'P{i},{j},-1'] = [1,-(1+i*j*h)/b,i,j*h/b]
        trace.extend([(f'P{i},{j},1','',f'Q{j},{-i}'),
                      (f'P{i},{j},-1','',f'S{-i},{-j}'),
                      (q,'',f'P{-j},{i},-1'),
                      (s,'',f'P{i},{j},1')])
    u = 'P1,-1,-1 P-1,-1,-1'
    v = 'S1,1 Q-1,1'
    m = 'w Q1,1'
    n = 'y P-1,1,1'
    g = 'y '+v
    k = 'y w P-1,1,1'
    trace.extend([(u,'P1,-1,-1',v),(v,'S1,1',u),
                  (m,'Q1,-1',n),(n,'P-1,1,-1',m),
                  (g,v,k),(k,n,g),('full',g,'full')])

    verify_filtration(pts, trace, R, excluded)
    print("PASS tangent open: 23 nonzero right ideals, all closed fibers",flush=True)


def verify_filtration(pts, trace, R, excluded):
    @lru_cache(None)
    def basis(name):
        if name=='full':
            return sp.eye(4)
        rows = sp.Matrix([pts[p] for p in name.split()]) if name else sp.zeros(0,4)
        return frame(polynomial_rows(rows))

    @lru_cache(None)
    def degree_two(name):
        if not name:
            return sp.zeros(0,6)
        return (sp.kronecker_product(basis(name), sp.eye(4))*R).applyfunc(sp.expand)

    @lru_cache(None)
    def dimensions(name):
        if not name:
            return (0,0,0,0,0)
        w = basis(name)
        left = sp.Matrix.hstack(*[(sp.kronecker_product(sp.eye(4), row)*R).applyfunc(sp.expand)
                                  for row in (w[i,:] for i in range(w.rows))])
        matrices = [degree_two(name),left]
        ranks = [domain(matrix).rank() for matrix in matrices]
        for matrix, rank in zip(matrices,ranks):
            lower(matrix,rank,excluded)
        return (0,domain(w).rank(),*ranks,1)

    expected = (1,4,6,4,1)
    labels = {'',*(name for name,_,_ in trace)}
    for name,parent,colon in trace:
        assert parent in labels and colon in labels
        w,p,c = map(basis,(name,parent,colon))
        wh,ph,ch = map(dimensions,(name,parent,colon))
        assert wh[1]==ph[1]+1 and domain(w.col_join(p)).rank()==wh[1]
        mixed = (sp.kronecker_product(w,c)*R).applyfunc(sp.expand)
        assert domain(degree_two(parent).col_join(mixed)).rank()==ph[2], (name, parent, colon)
        assert tuple(e-a for e,a in zip(expected,ch)) == tuple(x-y for x,y in zip(wh[1:],ph[1:]))+(0,)


if __name__ == "__main__":
    verify_dual()
    verify_flags()
