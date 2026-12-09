"""Cubic parent constraints and scheme-valued rank certificates for four plane nets."""
from itertools import combinations, product
from pathlib import Path
import json
import sympy as sp


LETTERS = range(3)
PAIRS = list(product(LETTERS,repeat=2))
QUADRICS = [w for w in PAIRS if w[0]<=w[1]]
CUBICS = list(product(LETTERS,repeat=3))
b,c,d = sp.symbols('b c d')
VARIABLES = [b,c,d]
NETS = {
    'N1': [b*d,c*d,b*c+d*d],
    'N2': [b*c,d*(b-c),d*d],
    'D0': [c*c,d*d,b*c],
    'D1': [c*c,d*d,b*(c+d)],
}


def cubic_family(w):
    net = sp.Matrix([[sp.Poly(q,b,c,d).coeff_monomial(VARIABLES[i]*VARIABLES[j])
                      for i,j in QUADRICS] for q in w])
    annihilator = net.nullspace()
    def coeff(i,j):
        return QUADRICS.index(tuple(sorted((i,j))))
    equations = sp.Matrix([[int(x==i)*n[coeff(y,z)] for x,y,z in CUBICS] for n in annihilator for i in LETTERS]+
                          [[int(z==i)*n[coeff(x,y)] for x,y,z in CUBICS] for n in annihilator for i in LETTERS])
    frame = sp.Matrix.hstack(*equations.nullspace())
    h = sp.symbols('h:'+str(frame.cols))
    g = dict(zip(CUBICS,frame*sp.Matrix(h)))
    left = sp.Matrix([[g[i,j,k] for j,k in PAIRS] for i in LETTERS])
    right = sp.Matrix([[g[j,k,i] for j,k in PAIRS] for i in LETTERS])
    piv = net.rref()[1]
    def symmetric(m):
        block = sp.Matrix([[sum(m[i,PAIRS.index((j,k))] for j,k in set([(j,k),(k,j)]))
                            for j,k in QUADRICS] for i in LETTERS])
        return block[:,piv]*net[:,piv].inv()
    return left,right,symmetric(left),symmetric(right),h


def equations(name):
    l,r,a,b,h = cubic_family(NETS[name])
    initial = a-b
    nonzero = next(v for v in initial[0,:] if v)
    assert all(sp.cancel(v/nonzero).is_number for v in initial)
    conditions = [nonzero-1]
    for row in initial.T.nullspace():
        conditions += list(row.T*(l-r))
    sol = sp.solve(conditions,h,dict=True,simplify=False)[0]
    l,r,a,b = [m.subs(sol) for m in (l,r,a,b)]
    delta,m = a-b,l.col_join(r)
    values = []
    for p in ([0,1] if name.startswith('N') else [0]):
        ids = [j for j in LETTERS if j!=p]
        jmat = sp.Matrix([[m[i,PAIRS.index((j,p))]-sp.I*m[i,PAIRS.index((p,j))] for j in ids] for i in range(6)])
        for rows in combinations(range(6),2):
            values.append(sp.expand(jmat[list(rows),:].det()))
    if name in ('D0','D1'):
        e = sp.Symbol('e')
        p = [1,0,e] if name=='D0' else [1,e,-e]
        jmat = sp.Matrix([[sum(p[t]*(m[i,PAIRS.index((j,t))]-sp.I*m[i,PAIRS.index((t,j))]) for t in LETTERS)
                           for j in LETTERS] for i in range(6)])
        for rows,cols in product(combinations(range(6),2),combinations(LETTERS,2)):
            values.append(sp.expand(jmat[list(rows),list(cols)].det()).coeff(e,1))
    rows,cols = list(delta.T.rref()[1]),list(delta.rref()[1])
    missing = next(i for i in LETTERS if i not in cols)
    inv = delta.extract(rows,cols).inv()
    pivot_words = inv*(l-r)[rows,:]
    z = sp.symbols('z0:3')
    for i in range(6):
        lift,sym = m[i,:],a[i,:] if i<3 else b[i-3,:]
        coeff = sym[:,cols]
        residual = lift-coeff*pivot_words
        scalar = sym[missing]-(coeff*inv*delta[rows,missing])[0]
        for j,pair in enumerate(combinations(LETTERS,2)):
            values.append(sp.expand(residual[PAIRS.index(pair)]-scalar*z[j]))
    out=[]
    for f in values:
        if f and f not in out and -f not in out:
            out.append(f)
    return out,sp.expand((a-sp.I*b).det())


def main():
    path = Path(__file__).resolve().parents[1]/'certificates'/'scalar_quarter_onepoint_ex328_single_syzygy.json'
    cert = json.loads(path.read_text())
    for case in NETS:
        rows,det = equations(case)
        weights = [sp.sympify(p.replace('^','**'),locals={'ii':sp.I}) for p in cert[case]]
        assert len(weights)==len(rows)
        assert sp.expand(sum(w*f for w,f in zip(weights,rows))-det)==0
    print('PASS. Original cubic identities force the reduced tangent determinant to vanish on all four noncyclic single-syzygy nets.')


if __name__=='__main__':
    main()
