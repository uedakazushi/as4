"""Exclude the remaining common-factor and three-direction path cubic charts.

All coefficient boundaries are retained. Cubic dimension obstructions are
exact identities, not finite-field tests or claims of sufficient regularity.
"""
import json
from itertools import product
from pathlib import Path
import sympy as sp
from verify_double_jordan22 import candidates


def main():
    root = Path(__file__).resolve().parents[1]
    source = json.loads((root/'certificates/semisimple22_reduction_certificate.json').read_text())
    a, u, w, F, M, _ = candidates(0, 0)
    b, q, z = sp.symbols('b:16'), sp.symbols('q:4'), sp.symbols('z:6')
    r, h, beta = sp.symbols('r h beta')
    domain = sp.QQ_I.frac_field(*b, r, h)

    def red(value):
        n, d = sp.cancel(value).as_numer_denom()
        return sp.factor(sp.rem(n*sp.invert(d, a*a-sp.I, a, domain=domain),
                                a*a-sp.I, a, domain=domain))

    q0, q1, q2, q3 = q
    matrices = {
        'L_infinity_line': sp.Matrix([[0,q1,0,0,0,-q0],[-q0,0,0,q2,0,0],[-q1,0,0,0,q2,0],
            [0,0,-q1,0,0,q2],[0,q3,0,0,0,-q1],[-q2,0,0,q3,0,0],[-q3,0,0,0,q3,0],[0,0,-q3,0,0,q3]]),
        'P_line': sp.Matrix([[0,q1,0,0,q0,-q0],[0,0,-q0,q2,0,0],[-q1,0,0,0,q2,0],
            [0,0,-q1,0,0,q2],[0,q3,0,0,q1,-q1],[0,0,-q2,q3,0,0],[-q3,0,0,0,q3,0],[0,0,-q3,0,0,q3]])}
    branches = {
        'L_infinity_line': [([0,1,0,0], [0,0,0,r,h,0], [0,0,r,h,0,0,0,0]+[0]*8),
                           ([0,0,1,0], [0,r,h,0,0,0], [0]*8+[0,0,r,0,0,0,h,0])],
        'P_line': [([0,1,0,0], [0,0,0,r,h,h], [0,0,r,h,0,0,0,0]*2),
                   ([0,0,1,0], [r,h,0,0,0,0], [0,0,-h,0,0,0,r,0]+[0]*8)]}
    reports, path_flattenings = [], []
    for name in matrices:
        chart = next(c for c in source['all_sixteen_B_coefficients_retained'] if c['name'] == name)
        values = {v: 0 for v in u[:16]}
        if name == 'L_infinity_line':
            values[u[8]] = 1
        else:
            values[u[4]], values[u[6]] = 1, 1
        values.update(dict(zip(u[16:], b)))
        mc = M.subs(values)
        rows, cols, other = chart['pivot_rows'], chart['pivot_columns'], chart['remaining_columns']
        top = mc[rows, :]
        residual = mc[4:, other]-mc[4:, cols]*top[:, cols].inv()*top[:, other]
        L = sp.Matrix(4, 6, lambda i,j: red(residual[i,j]/a**(2 if other[j] < 4 else 3)))
        reference = sp.sympify(chart['rank_one_residual'], locals={'Matrix': sp.Matrix, 'I': sp.I, **{str(v):v for v in b}})
        assert (L-reference).applyfunc(sp.expand) == sp.zeros(4,6)
        linear_map = sp.Matrix(list(L)).jacobian(b)
        C = matrices[name]
        constraints = sp.Matrix([[sp.expand(f).coeff(qi).coeff(zj) for qi in q for zj in z] for f in C*sp.Matrix(z)])
        assert linear_map.rank() == 16 and constraints.rank() == 8
        assert (constraints*linear_map).applyfunc(sp.expand) == sp.zeros(8,16)
        P = sp.eye(4); P[2,3] = beta
        av = values | {v: 0 for v in u[16:]}
        wa = w.subs(av)
        assert (sp.kronecker_product(P,P,P,P)*wa-wa).applyfunc(sp.expand) == sp.zeros(256,1)
        for Q,Z,coefficients in branches[name]:
            cb = C.subs(dict(zip(q,Q)))
            assert cb.rank() == 4 and cb*sp.Matrix(Z) == sp.zeros(8,1)
            assert sp.Matrix(Z).jacobian([r,h]).rank() == 2
            replacement = dict(zip(b,coefficients))
            assert (L.subs(replacement)-sp.Matrix(Q)*sp.Matrix([Z])).applyfunc(sp.expand) == sp.zeros(4,6)
            if name == 'L_infinity_line':
                mb = mc.subs(replacement)
                if Q[1]:
                    assert (mb[:,5]-sp.I*sp.eye(8)[:,0]).applyfunc(red) == sp.zeros(8,1)
                else:
                    assert (mb[:,0]+sp.I*a*sp.eye(8)[:,2]).applyfunc(red) == sp.zeros(8,1)
                    assert (mb[0,:]-sp.I*sp.eye(8)[5,:]).applyfunc(red) == sp.zeros(1,8)
                    assert (mb[2,:]+sp.I*a*sp.eye(8)[0,:]).applyfunc(red) == sp.zeros(1,8)
            else:
                path_flattenings.append(F.subs(values).subs(replacement).applyfunc(red))
        reports.append({'chart': name, 'constraint_matrix': str(C), 'residual': str(L),
                        'linear_image_rank':16, 'branches':[{'Q':Q,'Z':list(map(str,Z)),
                        'B':list(map(str,B))} for Q,Z,B in branches[name]]})

    relation_terms = [
        [{(0,1):a,(3,2):-r,(3,3):-h},{(1,0):1,(1,1):1},{(2,3):1},
         {(0,2):1,(1,2):1},{(2,0):1},{(2,0):r,(2,1):r,(3,0):h,(3,1):h}],
        [{(1,0):1,(1,1):1,(2,3):-a*h,(3,3):a*r},{(0,1):1},{(3,2):1},
         {(0,2):1,(1,2):1},{(2,0):1},{(0,2):-h,(0,3):r}]]
    syzygies = [
        [([(1,2,1)],[(1,3,1)]), ([(3,0,1)],[(0,4,1),(1,4,1)]),
         ([(3,3,1)],[(0,2,1),(1,2,1)]), ([(4,1,a),(2,2,-r),(2,3,-h)],[(2,0,1)]),
         ([(0,0,1),(0,1,1)],[(0,1,a),(3,5,-1)])],
        [([(1,0,1),(1,1,1),(5,3,a)],[(0,0,1)]),
         ([(0,2,1)],[(1,3,1),(2,2,-a*h),(3,2,a*r)]),
         ([(3,0,1)],[(0,4,1),(1,4,1)]), ([(2,0,1)],[(3,4,1)]), ([(4,1,1)],[(2,1,1)])]]
    syzygy_reports = []
    for branch, terms in enumerate(relation_terms):
        R = sp.Matrix(16,6,lambda i,j:terms[j].get(divmod(i,4),0))
        rank_minors = []
        for substitution in ({}, {r:0}):
            rc, fc = R.subs(substitution), path_flattenings[branch].subs(substitution)
            rows = list(rc.T.rref()[1])
            determinant = sp.factor(rc[rows,:].det())
            assert determinant in (a*r,-a*h,-r,h)
            assert (fc-rc*rc[rows,:].inv()*fc[rows,:]).applyfunc(red) == sp.zeros(16)
            rank_minors.append({'r_zero':bool(substitution),'rows':rows,'determinant':str(determinant)})
        cubic, N = sp.zeros(64,48), sp.zeros(48,5)
        for i,j,k in product(range(4),repeat=3):
            for ell in range(6):
                cubic[16*i+4*j+k,4*ell+k] = R[4*i+j,ell]
                cubic[16*i+4*j+k,24+6*i+ell] = -R[4*j+k,ell]
        for col,(left,right) in enumerate(syzygies[branch]):
            for ell,k,value in left: N[4*ell+k,col] = value
            for k,ell,value in right: N[24+6*k+ell,col] = value
        assert (cubic*N).applyfunc(sp.expand) == sp.zeros(64,5)
        rows = [0,6,12,15,17] if branch == 0 else [2,4,8,12,17]
        determinant = N[rows,:].det()
        assert determinant == (a if branch == 0 else 1)
        syzygy_reports.append({'Q':'SZ' if branch == 0 else 'ZS','R':str(R),'relation_rank_patches':rank_minors,
                               'syzygies':str(N),'independence_rows':rows,'determinant':str(determinant)})
    report = {'status':'PASS','scope':'L_infinity_line, its opposite L_line(t=0), and P_line excluded.',
              'Q_coverage':'q3 nonzero forces square; q3=0 and q1*q2 nonzero forces zero kernel; shear removes q0 in the two remaining branches.',
              'charts':reports,'common_factor_obstruction':'SZ gives X^2; ZS gives the cycle Y -> X -> S -> Y.',
              'path_syzygies':syzygy_reports,'Hilbert_obstruction':'dim A_3 >=21 in both P branches, for every nonzero pair (r,h).',
              'remaining':'X and nonzero L_t charts, rank (3,3), global coverage and independent audit.'}
    (root/'certificates/path_cubic22_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: common-factor line and P cubic charts excluded in all coefficient branches')


if __name__ == '__main__':
    main()
