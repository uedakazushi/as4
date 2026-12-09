"""Complete X_full coverage, including exact degree-seven exclusions.

The two excluded quadratic algebras have Frobenius quadratic duals with
Hilbert series (1+t)^4 but are not Koszul. Every rank is computed in Q(zeta8).
"""
from itertools import combinations, product
import json
from pathlib import Path
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_double_jordan22 import candidates


def exact_hilbert(R, a, last_degree, parameters=(), algebraic_root=None):
    """Exact dimensions over a specified number field and optional parameters."""
    alpha = sp.sqrt(2)*(1+sp.I)/2 if algebraic_root is None else algebraic_root
    K = sp.QQ.algebraic_field(alpha)
    if algebraic_root is None:
        assert list(K.mod.to_list()) == [1, 0, 0, 0, 1]
    if parameters:
        K = K.frac_field(*parameters)
    rc = R.subs(a, alpha)
    relations = [[(i, j, K.from_sympy(rc[4*i+j, ell]))
                  for i, j in product(range(4), repeat=2) if rc[4*i+j, ell] != 0]
                 for ell in range(R.cols)]
    return exact_hilbert_from_coefficients(relations,K,last_degree)


def exact_hilbert_from_coefficients(relations,K,last_degree):
    """Same quotient algorithm for relation coefficients already in a field."""
    mult = {i: {i: K.one} for i in range(4)}
    dimensions, report = [1, 4], []
    for n in range(2, last_degree+1):
        data = {}
        for prefix in range(dimensions[n-2]):
            for ell, relation in enumerate(relations):
                row = {}
                for i, j, coefficient in relation:
                    for k, value in mult[4*prefix+i].items():
                        key = 4*k+j
                        row[key] = row.get(key, K.zero)+coefficient*value
                row = {k: value for k, value in row.items() if value}
                if row:
                    data[len(relations)*prefix+ell] = row
        shape = (len(relations)*dimensions[n-2], 4*dimensions[n-1])
        matrix = DomainMatrix(data, shape, K)
        echelon, pivots = matrix.rref(method='GJ')
        rows = echelon.to_dod()
        free = [j for j in range(shape[1]) if j not in pivots]
        free_index = {c: k for k, c in enumerate(free)}
        new_mult = {c: {j: K.one} for j, c in enumerate(free)}
        for k, c in enumerate(pivots):
            new_mult[c] = {free_index[j]: -value for j, value in rows[k].items()
                           if j in free_index and value}
        coordinate_map = DomainMatrix({k: row for k, row in new_mult.items() if row},
                                      (shape[1], len(free)), K)
        assert (matrix*coordinate_map).is_zero_matrix
        # The free rows of coordinate_map are an identity; row operations
        # certify the complementary rank, hence these are exact quotient bases.
        dimensions.append(len(free))
        report.append({'degree': n, 'shape': shape, 'rank': len(pivots),
                       'dimension': len(free), 'free_columns': free})
        mult = new_mult
    return dimensions, report


def main():
    root = Path(__file__).resolve().parents[1]
    a, u, w, F, M, _ = candidates(0, 0)
    b, q, z = sp.symbols('b:16'), sp.symbols('q:4'), sp.symbols('z:6')
    r, h = sp.symbols('r h')
    alpha_scale, beta_scale, gamma_scale = sp.symbols('alpha_scale beta_scale gamma_scale', nonzero=True)
    domain = sp.QQ_I.frac_field(*b, r, h, alpha_scale, beta_scale, gamma_scale)

    def red(value):
        n, d = sp.cancel(value).as_numer_denom()
        return sp.factor(sp.rem(n*sp.invert(d, a*a-sp.I, a, domain=domain),
                                a*a-sp.I, a, domain=domain))

    values = {v: 0 for v in u[:16]}
    values[u[4]], values[u[11]] = 1, 1
    values.update(dict(zip(u[16:], b)))
    mc = M.subs(values)
    source = json.loads((root/'certificates/semisimple22_reduction_certificate.json').read_text())
    chart = next(c for c in source['all_sixteen_B_coefficients_retained'] if c['name'] == 'X_full')
    rows, cols, other = chart['pivot_rows'], chart['pivot_columns'], chart['remaining_columns']
    top = mc[rows, :]
    residual = mc[4:, other]-mc[4:, cols]*top[:, cols].inv()*top[:, other]
    L = sp.Matrix(4, 6, lambda i,j: red(residual[i,j]/a**(2 if other[j] < 4 else 3)))
    linear_map = sp.Matrix(list(L)).jacobian(b)
    assert linear_map.rank() == 16
    q0, q1, q2, q3 = q
    C = sp.Matrix([[0,-q0,0,q0,0,0], [0,q2,0,-q1,0,0], [0,q1,-sp.I*q0,q2,0,-q0],
                   [-q1,0,0,0,q2,0], [0,q3,0,0,-sp.I*q0,-q1], [sp.I*q0,0,-sp.I*q2,q3,0,0],
                   [-q3,0,0,0,q3,0], [sp.I*q2,0,-sp.I*q3,0,sp.I*q1,q3]])
    constraints = sp.Matrix([[sp.expand(f).coeff(qi).coeff(zj) for qi in q for zj in z]
                             for f in C*sp.Matrix(z)])
    assert constraints.rank() == 8
    assert (constraints*linear_map).applyfunc(sp.expand) == sp.zeros(8,16)
    minors = [sp.factor(C[list(rr), :].det()) for rr in combinations(range(8),6)]
    patches = [({q0:1}, [q1,q2,q3], [q3*(q1-q2)**2, q3*(q2*q2-q3)**2]),
               ({q0:1,q3:0}, [q1,q2], [(q1-q2)*(q1*q1+q2*q2), q2**3*(q1*q1+q2*q2)]),
               ({q0:0,q1:1}, [q2,q3], [q2*(q2*q2+1)**2, q3*q3*(q2*q2+1)]),
               ({q0:0,q1:0,q2:1}, [q3], [q3*q3])]
    patch_reports = []
    for substitution, variables, consequences in patches:
        gb = sp.groebner([f.subs(substitution) for f in minors], *variables, domain=sp.QQ_I, order='lex')
        assert all(gb.reduce(sp.expand(f))[1] == 0 for f in consequences)
        patch_reports.append({'patch':str(substitution),'lex_basis':list(map(str,gb)),
                              'used_consequences':list(map(str,consequences))})
    branches = []
    for Q, Z, coefficients, free in [
        ([0,1,0,0], [0,0,r,0,0,0], [0,0,r/2,0,0,0,0,0,0,0,0,0,0,sp.I*r/2,0,0], [0,3,12,15]),
        ([0,0,1,0], [0,0,0,0,0,r], [0,0,sp.I*r/2,0,0,0,0,0,0,0,0,0,0,r/2,0,0], [5,6,9,10])]:
        cq = C.subs(dict(zip(q,Q)))
        assert cq.rank() == 5 and cq*sp.Matrix(Z) == sp.zeros(8,1)
        replacement = dict(zip(b,coefficients))
        assert (L.subs(replacement)-sp.Matrix(Q)*sp.Matrix([Z])).applyfunc(sp.expand) == sp.zeros(4,6)
        assert F.subs(values).subs(replacement)[free,:] == sp.zeros(4,16)
    rank_reports = []
    for epsilon in (1,-1):
        Q = [0,1,epsilon*sp.I,0]
        Z = [epsilon*sp.I*h,-epsilon*sp.I*r,0,r,h,0]
        B0 = [-epsilon*r,0,0,h,0,epsilon*sp.I*h,-h,0,
              0,-epsilon*sp.I*r,r,0,epsilon*sp.I*r,0,0,sp.I*h]
        cq = C.subs(dict(zip(q,Q)))
        assert cq.rank() == 4 and cq*sp.Matrix(Z) == sp.zeros(8,1)
        replacement = dict(zip(b,B0))
        assert (L.subs(replacement)-sp.Matrix(Q)*sp.Matrix([Z])).applyfunc(sp.expand) == sp.zeros(4,6)
        wc = w.subs(values).subs(replacement)
        scales = [alpha_scale,beta_scale,gamma_scale,gamma_scale*alpha_scale/beta_scale]
        transformed = sp.Matrix([coefficient*sp.prod(scales[k] for k in word)
                                 for word,coefficient in zip(product(range(4),repeat=4),wc)])
        normalized = wc.subs({r:r*gamma_scale**2/(alpha_scale*beta_scale),
                              h:h*gamma_scale**2*alpha_scale/beta_scale**3},simultaneous=True)
        assert (transformed-alpha_scale**2*beta_scale*gamma_scale*normalized).applyfunc(red) == sp.zeros(256,1)
        fc = F.subs(values).subs(replacement)
        assert fc.subs(r,0)[[5,6,9,10],:] == sp.zeros(4,16)
        assert fc.subs(h,0)[[0,3,12,15],:] == sp.zeros(4,16)
        Q1 = [1,1,epsilon*sp.I,0]
        Z1 = [-epsilon*r,0,sp.I*r,0,sp.I*r,r]
        B1 = [sp.I*r,sp.I*r,(-epsilon+sp.I)*r/2,sp.I*r,-epsilon*r,-epsilon*r,-sp.I*r,0,
              0,0,0,0,0,(-1+epsilon*sp.I)*r/2,0,-r]
        cq = C.subs(dict(zip(q,Q1)))
        assert cq.rank() == 5 and cq*sp.Matrix(Z1) == sp.zeros(8,1)
        replacement1 = dict(zip(b,B1))
        assert (L.subs(replacement1)-sp.Matrix(Q1)*sp.Matrix([Z1])).applyfunc(sp.expand) == sp.zeros(4,6)
        terms = [{(0,1):1,(3,2):a*(epsilon*a*a-1)/2,(3,3):-a},
                 {(0,2):1,(3,1):a**3},
                 {(0,3):1,(2,0):-epsilon*a**3,(3,0):-epsilon*a**3,(3,1):-epsilon*a},
                 {(1,0):1,(2,3):a*(-epsilon-a*a)/2,(3,3):-a**3},
                 {(1,3):1,(2,0):a**3}, {(2,2):1,(2,3):1,(3,2):epsilon*a*a}]
        R = sp.Matrix(16,6,lambda i,j:terms[j].get(divmod(i,4),0))
        pivot = [1,2,3,4,7,10]
        assert R[pivot,:] == sp.eye(6)
        fc1 = F.subs(values).subs(replacement1).subs(r,1)
        assert (fc1-R*fc1[pivot,:]).applyfunc(red) == sp.zeros(16)
        dimensions, ranks = exact_hilbert(R,a,7)
        assert dimensions == [1,4,10,20,35,56,84,123]
        dual = sp.Matrix.hstack(*R.T.nullspace())
        dual_dimensions, dual_ranks = exact_hilbert(dual,a,5)
        assert dual_dimensions == [1,4,6,4,1,0]
        # Actual tensor ranks give nondegenerate pairings in this quadratic dual.
        wc1 = w.subs(values).subs(replacement1).subs(r,1).applyfunc(red)
        for slot in range(3):
            for outside in product(range(4),repeat=2):
                indices = []
                for pair in product(range(4),repeat=2):
                    word = outside[:slot]+pair+outside[slot:]
                    indices.append(sum(letter*4**(3-k) for k,letter in enumerate(word)))
                vector = wc1[indices,:]
                assert (vector-R*vector[pivot,:]).applyfunc(red) == sp.zeros(16,1)
        for n, expected in [(1,4),(2,6),(3,4)]:
            flat = sp.Matrix(4**n,4**(4-n),list(wc1))
            alpha = sp.sqrt(2)*(1+sp.I)/2
            field = sp.QQ.algebraic_field(alpha)
            entries = [[field.from_sympy(value.subs(a,alpha)) for value in row] for row in flat.tolist()]
            field_matrix = DomainMatrix(entries,flat.shape,field)
            assert len(field_matrix.rref()[1]) == expected
        branches.append({'epsilon':epsilon,'c_zero_B':list(map(str,B0)),
                         'c_one_B':list(map(str,B1)),'c_one_relations':str(R)})
        rank_reports.append({'epsilon':epsilon,'A_dimensions':dimensions,'A_rank_steps':ranks,
                             'dual_dimensions':dual_dimensions,'dual_rank_steps':dual_ranks})
    report = {'status':'PASS','scope':'All AS4 targets in the normalized X_full cubic chart are exactly H_a, a^4=-1.',
              'constraint_matrix':str(C),'residual':str(L),'projective_patches':patch_reports,
              'branches':branches,'degree_seven_exclusions':rank_reports,
              'non_Koszul_examples':'The c=1 quadratic duals are Frobenius with Hilbert (1+t)^4 but fail Koszulity; A_7 has dimension 123.',
              'normalization':'For c=0 use delta=gamma*alpha/beta, r_prime=r*gamma^2/(alpha*beta), h_prime=h*gamma^2*alpha/beta^3. For c!=0 first make c=1, then scale both V letters.',
              'remaining':'Dependent X cubics, nonzero L_t, rank (3,3), global classification and independent audit.'}
    (root/'certificates/x_full22_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: X_full complete coverage and exact degree-seven non-Koszul Frobenius boundary exclusions')


if __name__ == '__main__':
    main()
