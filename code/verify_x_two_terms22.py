"""All X_line_two_terms targets: sixteen J_(a,q), with exact finite filtrations."""
from itertools import combinations
import json
from pathlib import Path
import sympy as sp
from verify_double_jordan22 import candidates
from apolar_filtration import certify_apolar_filtration


def main():
    root = Path(__file__).resolve().parents[1]
    a,u,w,F,M,_ = candidates(0,0)
    b,q,z = sp.symbols('b:16'),sp.symbols('q:4'),sp.symbols('z:6')
    r,gamma = sp.symbols('r gamma')
    domain = sp.QQ_I.frac_field(*b,r,gamma)

    def red(value):
        n,d = sp.cancel(value).as_numer_denom()
        return sp.factor(sp.rem(n*sp.invert(d,a*a-sp.I,a,domain=domain),a*a-sp.I,a,domain=domain))

    def red4(value):
        n,d = sp.cancel(value).as_numer_denom()
        return sp.factor(sp.rem(n*sp.invert(d,a**4+1,a,domain=sp.QQ.frac_field(gamma)),
                                a**4+1,a,domain=sp.QQ.frac_field(gamma)))

    values = {v:0 for v in u[:16]}
    values[u[4]],values[u[10]] = 1,1
    values.update(dict(zip(u[16:],b)))
    mc = M.subs(values)
    source = json.loads((root/'certificates/semisimple22_reduction_certificate.json').read_text())
    chart = next(c for c in source['all_sixteen_B_coefficients_retained'] if c['name']=='X_line_two_terms')
    rows,cols,other = chart['pivot_rows'],chart['pivot_columns'],chart['remaining_columns']
    top = mc[rows,:]
    raw = mc[4:,other]-mc[4:,cols]*top[:,cols].inv()*top[:,other]
    L = sp.Matrix(4,6,lambda i,j:red(raw[i,j]/a**(2 if other[j]<4 else 3)))
    linear_map = sp.Matrix(list(L)).jacobian(b)
    assert linear_map.rank() == 16
    q0,q1,q2,q3 = q
    C = sp.Matrix([[-q0,0,q2,sp.I*q1,-q0,0],[0,-q0,sp.I*q1,q2,0,-q0],
                   [-q1,0,0,0,q2,0],[0,-q1,0,0,0,q2],[-q2,0,q3,0,0,sp.I*q1],
                   [0,-q2,0,q3,sp.I*q1,0],[-q3,0,0,0,q3,0],[0,-q3,0,0,0,q3]])
    constraints = sp.Matrix([[sp.expand(f).coeff(qi).coeff(zj) for qi in q for zj in z] for f in C*sp.Matrix(z)])
    assert constraints.rank() == 8
    assert (constraints*linear_map).applyfunc(sp.expand) == sp.zeros(8,16)
    minors = [sp.factor(C[list(rr),:].det()) for rr in combinations(range(8),6)]
    patches = [({q0:1},[q1,q2,q3],[q3**3*(q1-q2)**2,q3*q3*(q2*q2-q3)**2]),
               ({q0:1,q3:0},[q1,q2],[(q1*q1+q2*q2)*(q1**4+q2**4)]),
               ({q0:0,q1:1},[q2,q3],[q3*q3,(q2*q2+1)*(q2**4+1)]),
               ({q0:0,q1:0,q2:1},[q3],[sp.Integer(1)])]
    patch_reports = []
    for substitution,variables,consequences in patches:
        gb = sp.groebner([f.subs(substitution) for f in minors],*variables,domain=sp.QQ_I,order='lex')
        assert all(gb.reduce(sp.expand(f))[1] == 0 for f in consequences)
        patch_reports.append({'patch':str(substitution),'lex_basis':list(map(str,gb)),
                              'used_consequences':list(map(str,consequences))})
    for scalar in (sp.I,-sp.I):
        Q = sp.Matrix([0,1,scalar,0])
        Z = sp.Matrix([0,0,-sp.I*r/scalar,r,0,0])
        coefficients = [0,0,-sp.I*r/scalar,0,0,0,0,0,0,0,r,0,0,0,0,0]
        assert C.subs(dict(zip(q,Q))).rank() == 5
        assert C.subs(dict(zip(q,Q)))*Z == sp.zeros(8,1)
        replacement = dict(zip(b,coefficients))
        assert (L.subs(replacement)-Q*Z.T).applyfunc(sp.expand) == sp.zeros(4,6)
        assert F.subs(values).subs(replacement)[[0,3,12,15],:] == sp.zeros(4,16)
    families = []
    for scalar in (a,-a,a**3,-a**3):
        kappa = red4(-a*a*scalar*scalar)
        assert kappa in (1,-1)
        Q = sp.Matrix([0,1,scalar,0])
        Z = sp.Matrix([scalar*r,-sp.I*scalar**3*r,0,0,r,-sp.I*scalar*scalar*r])
        assert (C.subs(dict(zip(q,Q)))*Z).applyfunc(red) == sp.zeros(8,1)
        # Rank five is certified by a nonzero unit minor over Q(a).
        cq = C.subs(dict(zip(q,Q))).applyfunc(red)
        five_minors = [red(cq[list(rr),list(cc)].det()) for rr in combinations(range(8),5)
                       for cc in combinations(range(6),5)]
        assert any(value != 0 for value in five_minors)
        B1 = [0,0,0,r,0,scalar*r,scalar*scalar*r,0]
        B2 = [kappa*value for value in B1]
        replacement = dict(zip(b,B1+B2))
        assert (L.subs(replacement)-Q*Z.T).applyfunc(red) == sp.zeros(4,6)
        wc = w.subs(values).subs(replacement).subs(r,1).applyfunc(red4)
        terms = [{(0,1):a,(3,3):-1},{(1,0):a,(3,3):-kappa},{(2,3):1,(3,2):scalar},
                 {(0,2):a,(2,1):-1},{(1,2):a,(2,0):-1},
                 {(0,3):scalar,(1,3):kappa*scalar,(3,0):a,(3,1):kappa*a}]
        R = sp.Matrix(16,6,lambda i,j:terms[j].get(divmod(i,4),0))
        pivot = [1,4,11,2,6,3]
        assert red4(R[pivot,:].det()) == -scalar
        fc = sp.Matrix(16,16,list(wc))
        assert (fc-R*R[pivot,:].inv()*fc[pivot,:]).applyfunc(red4) == sp.zeros(16)
        filtration = certify_apolar_filtration(wc,a)
        for component in (1,-1):
            diagonal = sp.diag(1,1,gamma,component)
            delta = sp.Integer(1) if kappa == 1 else a*a
            swapped = sp.Matrix([[0,1,0,0],[1,0,0,0],[0,0,gamma,0],[0,0,0,component*delta]])
            for P in (diagonal,swapped):
                image = sp.kronecker_product(P,P)*R
                assert (image-R*R[pivot,:].inv()*image[pivot,:]).applyfunc(red4) == sp.zeros(16,6)
        families.append({'q':str(scalar),'kappa':str(kappa),'B1':list(map(str,B1)),'B2':list(map(str,B2)),
                         'relations':str(R),'filtration':filtration,
                         'automorphism_components':'C2 x C2' if kappa == 1 else 'C4'})
    # The sole remaining X chart has an unconditional two-cycle. All B
    # coefficients, including the two-dimensional residual-map kernel, remain.
    one_term = {value:0 for value in u[:16]}
    one_term[u[4]] = 1
    one = M.subs(one_term)
    assert one[1,:] == -a**3*sp.eye(8)[0,:]
    assert one[2,:] == a*a*sp.eye(8)[4,:]
    report = {'status':'PASS','scope':'X_line_two_terms is sixteen J_(a,q); X_line_one_term is impossible. Together with X_full, all X projections give twenty classes.',
              'constraint_matrix':str(C),'residual':str(L),'Q_patches':patch_reports,
              'excluded_roots':'q=+/-a^2 gives a free quotient on X,Z',
              'regular_families':families,'isomorphisms':'a and q must both agree; Aut_gr=Gm^2 times the recorded group.',
              'one_term_exclusion':'Actual M rows give X S and S X for all sixteen B coefficients.',
              'all_X_classes':'four H plus sixteen J, separated by projection ranks (2,3) versus (2,2)',
              'remaining':'Nonzero L_t, rank (3,3), global coverage and independent audit.'}
    (root/'certificates/x_two_terms22_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all X projection classes, four exact J filtrations, parameter orbits and unconditional one-term cycle exclusion')


if __name__ == '__main__':
    main()
