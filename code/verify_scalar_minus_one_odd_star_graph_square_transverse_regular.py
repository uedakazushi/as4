"""Exact finite test at rational points in the transverse chart, using the native top."""
from functools import lru_cache
from itertools import product

import sympy as sp
from flint import fmpq
from verify_scalar_minus_one_odd_star_horizontal_complete import x,y,z,m,n,o,native
from verify_scalar_minus_one_odd_star_graph_square_smooth import transverse
from verify_scalar_minus_one_odd_star_graph_square_transverse_basis import complete_rules, e, K, C
from verify_scalar_minus_one_odd_star_graph_square_singular_regular import algebra_basis


def native_third(p, parameter):
    Q = x*x.T
    S = sp.eye(3)
    v = p*(parameter+1)
    _, matrix = native(Q,S,(v*y).row_join(sp.zeros(3,1)),parameter*S-(parameter+1)*Q,
                       parameter,parameter-1/p**2,full_tensor=True)
    matrix = matrix.subs({m:p*v,n:0,o:1})
    words = [''.join(pair) for pair in product('xyzt',repeat=2)]
    top = {w+u:matrix[i,j] for i,w in enumerate(words) for j,u in enumerate(words) if matrix[i,j]}
    assert top['zzzz'] == 1 and top == {w[-1]+w[:-1]:c for w,c in top.items()}
    rel = sp.Matrix([[r.get(w,0) for r in transverse(p, parameter)] for w in words])
    pivots = [words.index(w) for w in ('yz','zx','xy','tz','ty','zz')]
    assert rel[pivots,:].det() == 1
    inverse = rel[pivots,:].inv()
    columns = []
    for last in 'xyzt':
        column = []
        for letter in 'xyzt':
            pair = sp.Matrix([top.get(w+letter+last,0) for w in words])
            coeff = inverse*pair[pivots,:]
            assert rel*coeff == pair
            column.extend((j,letter,fmpq(str(c))) for j,c in enumerate(coeff) if c)
        columns.append(column)
    assert matrix.rank() == 6
    return columns


def rational_rank(rows):
    pivots = {}
    for row in rows:
        while row:
            j = min(row)
            scalar = row[j]
            if j not in pivots:
                pivots[j] = {k:b/scalar for k,b in row.items()}
                break
            for k,b in pivots[j].items():
                val = row.get(k,0)-scalar*b
                if val:
                    row[k] = val
                else:
                    row.pop(k,None)
    return len(pivots)


def test_point(p, parameter):
    p, parameter = sp.Rational(p), sp.Rational(parameter)
    assert p != 0 and parameter != -1 and p*p*parameter != 1
    columns = native_third(p,parameter)
    subst = {e.as_expr():1/p,K.as_expr():parameter,C.as_expr():1}
    tab = {l:{w:fmpq(str(sp.sympify(b.as_expr() if hasattr(b,'as_expr') else b).subs(subst)))
              for w,b in row.items()} for l,row in complete_rules().items()}

    return ranks_on_normal_basis(columns,tab)


def ranks_on_normal_basis(columns, tab, basis=algebra_basis):
    @lru_cache(None)
    def normal(word):
        for left, rhs in tab.items():
            i = word.find(left)
            if i >= 0:
                out = {}
                for term, coeff in rhs.items():
                    for w,b in normal(word[:i]+term+word[i+len(left):]).items():
                        out[w] = out.get(w,0)+coeff*b
                return {w:b for w,b in out.items() if b}
        return {word:fmpq(1)}

    ranks = []
    for d in range(3,11):
        target = basis(d-2)
        pos = {key:i for i,key in enumerate(target)}
        rows = []
        for column in columns:
            for j,w in basis(d-3):
                row = {}
                for r,letter,coeff in column:
                    for u,b in normal(letter+w).items():
                        shift = (len(w)+1-len(u))//2
                        i = r*len(target)+pos[j+shift,u]
                        row[i] = row.get(i,0)+coeff*b
                rows.append({i:b for i,b in row.items() if b})
        ranks.append(rational_rank(rows))
    return ranks


if __name__ == '__main__':
    assert test_point(1,0) == [4,15,36,70,120,189,280,396]
    print('PASS all eight exact transverse Koszul ranks at p=1, K=0')
