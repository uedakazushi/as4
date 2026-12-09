#!/usr/bin/env python3
"""Validate the finite terminal-atlas extraction and its exact sample matrices.

Usage (SymPy required)::

    python3 code/verify_moduli_atlas.py
    python3 code/verify_moduli_atlas.py --source-root .
    python3 code/verify_moduli_atlas.py --chart fourth_simple_0_126

The optional source root must contain all pinned files listed in the atlas.
Without it, source-byte verification is explicitly NOT performed.  This checker
does not reprove the source classifications, the all-parameter AS assertions, or
the completeness of the still partial extraction.  In particular rank(mu)=44
is a necessary low-degree check, never an AS-regularity decision procedure.

The routines return actual relation matrices and the universal relative-Aut
equations, so the JSON is usable as an input to later component computations.
Finite-point calculations use QQ(zeta_32), with omega=zeta_32^2. The FH2
quartic-block identities and the triple eighth-root relation factorization
are also checked with independent symbolic coefficients. No floating point or numerical tolerances are used.
Polynomial expressions are read by a restricted
AST evaluator; Python eval is not used.
"""
from __future__ import annotations

import argparse
import ast
import csv
import hashlib
import itertools
import json
from pathlib import Path

from sympy import I, QQ, exp, pi
from sympy.polys.matrices import DomainMatrix

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_ATLAS = REPO_ROOT / 'research/moduli/terminal_atlas.json'
FIELD = QQ.algebraic_field(exp(I*pi/16))
ZETA32 = FIELD.unit
OMEGA = ZETA32**2
ZERO, ONE = FIELD.zero, FIELD.one


def expression_names(expression: str) -> set[str]:
    tree = ast.parse(expression, mode='eval')
    allowed = (ast.Expression, ast.Constant, ast.Name, ast.Load, ast.UnaryOp,
               ast.UAdd, ast.USub, ast.BinOp, ast.Add, ast.Sub, ast.Mult,
               ast.Div, ast.Pow)
    for node in ast.walk(tree):
        if not isinstance(node, allowed):
            raise ValueError(f'Unsupported expression node: {type(node).__name__}')
        if isinstance(node, ast.Constant) and (not isinstance(node.value, int) or isinstance(node.value, bool)):
            raise ValueError('Only integer numeric literals are allowed')
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            power = ast.literal_eval(node.right)
            if not isinstance(power, int):
                raise ValueError('Powers must be literal integers')
    return {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}


def evaluate(expression: str, env: dict, coefficient_field=FIELD):
    expression_names(expression)

    def value(node):
        if isinstance(node, ast.Constant):
            return coefficient_field.convert(node.value)
        if isinstance(node, ast.Name):
            return env[node.id]
        if isinstance(node, ast.UnaryOp):
            return -value(node.operand) if isinstance(node.op, ast.USub) else value(node.operand)
        a = value(node.left)
        if isinstance(node.op, ast.Pow):
            return a**ast.literal_eval(node.right)
        b = value(node.right)
        if isinstance(node.op, ast.Add):
            return a+b
        if isinstance(node.op, ast.Sub):
            return a-b
        if isinstance(node.op, ast.Mult):
            return a*b
        if isinstance(node.op, ast.Div):
            if not b:
                raise ZeroDivisionError(expression)
            return a/b
        raise ValueError(ast.dump(node))

    return value(ast.parse(expression, mode='eval').body)


def zero_matrix(rows, columns):
    return [[ZERO for _ in range(columns)] for _ in range(rows)]


def dm(matrix):
    return DomainMatrix(matrix, (len(matrix), len(matrix[0])), FIELD)


def transpose(matrix):
    return [list(r) for r in zip(*matrix)]


def rank(matrix):
    return dm(matrix).rank()


def multiply(left, right):
    return dm(left).matmul(dm(right)).to_list()


def inverse(matrix):
    return dm(matrix).inv().to_list()


def identity(n):
    out = zero_matrix(n, n)
    for j in range(n):
        out[j][j] = ONE
    return out


def tensor_square(left, right=None):
    right = left if right is None else right
    return [[left[i//4][j//4]*right[i%4][j%4] for j in range(16)] for i in range(16)]


def is_zero(matrix):
    return all(not x for row in matrix for x in row)


def sparse_relations(relations, env):
    out = zero_matrix(16, len(relations))
    for j, terms in enumerate(relations):
        for word, coefficient in terms.items():
            assert len(word) == 2 and set(word) <= set('0123'), word
            out[4*int(word[0])+int(word[1])][j] += evaluate(coefficient, env)
    return out


def cyclic_tensor(seeds, nu, env, coefficient_field=FIELD):
    tensor = {}
    for word, coefficient in seeds.items():
        assert len(word) == 4 and set(word) <= set('0123'), word
        value = evaluate(coefficient, env, coefficient_field)
        for _ in range(4):
            if word in tensor:
                assert tensor[word] == value, ('inconsistent cyclic seeds', word)
            tensor[word] = value
            value = -nu[int(word[-1])]*value
            word = word[-1]+word[:-1]
        assert tensor[word] == value, ('cyclic closure failed', word)
    return tensor


def flatten_quartic(tensor, split=2):
    matrix = zero_matrix(4**split, 4**(4-split))
    for word, value in tensor.items():
        i = sum(int(c)*4**(split-1-j) for j,c in enumerate(word[:split]))
        j = sum(int(c)*4**(3-split-h) for h,c in enumerate(word[split:]))
        matrix[i][j] += value
    return matrix


def relation_pivot_chart(spanning):
    """One exact point chart. The JSON specifies all minor opens globally."""
    columns = tuple(dm(spanning).rref()[1])
    assert len(columns) == 6, ('relation rank is not six', len(columns))
    initial = [[r[j] for j in columns] for r in spanning]
    rows = tuple(dm(transpose(initial)).rref()[1])
    assert len(rows) == 6
    minor = [[initial[i][j] for j in range(6)] for i in rows]
    R = multiply(initial, inverse(minor))
    complement = [i for i in range(16) if i not in rows]
    D = zero_matrix(10,16)
    for j,k in enumerate(complement):
        D[j][k] = ONE
        for m,i in enumerate(rows):
            D[j][i] = -R[k][m]
    assert is_zero(multiply(D,R)) and rank(D) == 10
    return R, D, {'spanning_columns_zero_based':list(columns),'pivot_rows_zero_based':list(rows)}


def degree_three_matrix(R):
    matrix = zero_matrix(64,48)
    for x in range(4):
        for r in range(6):
            for i in range(4):
                for j in range(4):
                    value = R[4*i+j][r]
                    matrix[16*x+4*i+j][6*x+r] += value
                    matrix[16*i+4*j+x][24+4*r+x] += value
    return matrix


def commutative_monomials(n, degree):
    return [tuple(t.count(i) for i in range(n)) for t in itertools.combinations_with_replacement(range(n), degree)]


def partial_derivatives(cubic, env):
    out = [dict() for _ in range(4)]
    for monomial, coefficient in cubic.items():
        for j in range(4):
            count = monomial.count(str(j))
            if count:
                word = monomial.replace(str(j),'',1)
                out[j][word] = out[j].get(word,ZERO)+FIELD.convert(count)*evaluate(coefficient,env)
    return out


def symmetric_lift(terms):
    out = [ZERO]*16
    for word,value in terms.items():
        i,j = map(int,word)
        if i == j:
            out[4*i+j] += value
        else:
            out[4*i+j] += value/FIELD.convert(2)
            out[4*j+i] += value/FIELD.convert(2)
    return out


def ternary_degree_four_rank(contractions):
    """Rank of all length-four relations from three quadrics on three letters."""
    matrix = zero_matrix(81, 81)
    column = 0
    for left_length in range(3):
        for left in itertools.product(range(3), repeat=left_length):
            for right in itertools.product(range(3), repeat=2-left_length):
                for relation in range(3):
                    for i, j in itertools.product(range(3), repeat=2):
                        word = left+(i, j)+right
                        row = sum(letter*3**(3-h) for h, letter in enumerate(word))
                        matrix[row][column] = contractions[3*i+j][relation]
                    column += 1
    return rank(matrix)


def build_presentation(presentation, env, nu, sample):
    """Return a rank-six spanning matrix and family-specific finite rank tests."""
    kind = presentation['kind']
    auxiliary = {}
    if kind == 'six_quadratic_relations':
        return sparse_relations(presentation['relations'],env), auxiliary
    if kind == 'twisted_cyclic_quartic':
        tensor = cyclic_tensor(presentation['seeds'],nu,env)
        F = flatten_quartic(tensor)
        auxiliary['top_flattening_ranks'] = [rank(flatten_quartic(tensor,j)) for j in [1,2,3]]
        assert auxiliary['top_flattening_ranks'] == [4,6,4]
        return transpose(F) if presentation['relation_space'] == 'row_space' else F, auxiliary
    if kind == 'fixed_automorphism_twist':
        R, auxiliary = build_presentation(presentation['base_presentation'],env,nu,sample)
        H = [[evaluate(x,env) for x in r] for r in presentation['column_image_matrix']]
        return multiply(tensor_square(identity(4),inverse(H)),R), auxiliary
    if kind == 'central_cubic_extension':
        derivatives = partial_derivatives(presentation['cubic_coefficients'],env)
        lifted = [symmetric_lift(d) for d in derivatives]
        auxiliary['cubic_derivatives_rank'] = rank(transpose(lifted[1:]))
        assert auxiliary['cubic_derivatives_rank'] == 3
        gamma = evaluate(presentation['volume_coefficient'],env)
        R = zero_matrix(16,6)
        for j in range(3):
            R[j+1][j] = ONE
            R[4*(j+1)][j] = -ONE
        for r,(i,j,k) in enumerate([(1,2,3),(2,3,1),(3,1,2)],3):
            for word,value in enumerate(lifted[k]):
                R[word][r] = -value
            R[4*i+j][r] += gamma
            R[4*j+i][r] -= gamma
        # The three contractions of f=gamma*epsilon-sum x_j tensor H_j|x0=0.
        Cf = zero_matrix(9,3)
        for k in range(1,4):
            for i in range(1,4):
                for j in range(1,4):
                    v = -lifted[k][4*i+j]
                    if len({k,i,j}) == 3:
                        inversions = sum(a>b for p,a in enumerate([k,i,j]) for b in [k,i,j][p+1:])
                        v += gamma if inversions%2 == 0 else -gamma
                    Cf[3*(i-1)+j-1][k-1] = v
        auxiliary['f_contraction_rank'] = rank(Cf)
        assert auxiliary['f_contraction_rank'] == 3
        auxiliary['f_degree_four_rank'] = ternary_degree_four_rank(Cf)
        assert auxiliary['f_degree_four_rank'] == 66
        return R,auxiliary
    if kind == 'commutative_quadratic_dual':
        pivots = sample['pivot_columns']
        assert len(pivots) == 4 and sorted(set(pivots)) == pivots
        others = [i for i in range(10) if i not in pivots]
        Q = zero_matrix(4,10)
        for i,p in enumerate(pivots):
            Q[i][p] = ONE
            for j,q in enumerate(others):
                Q[i][q] = env['c'+str(i)+str(j)]
        mon2 = commutative_monomials(4,2)
        mon3 = commutative_monomials(4,3)
        mon5 = commutative_monomials(4,5)
        pos = {m:i for i,m in enumerate(mon5)}
        M5 = zero_matrix(56,80)
        for i in range(4):
            for j,m in enumerate(mon3):
                for k,n in enumerate(mon2):
                    M5[pos[tuple(a+b for a,b in zip(m,n))]][20*i+j] += Q[i][k]
        auxiliary['commutative_M5_rank'] = rank(M5)
        assert auxiliary['commutative_M5_rank'] == 56
        kernel = dm(Q).nullspace().to_list()
        assert len(kernel) == 6
        R = zero_matrix(16,6)
        for j,v in enumerate(kernel):
            for word,coef in zip(presentation['monomials'],v):
                a,b = map(int,word)
                R[4*a+b][j] += coef
                if a != b:
                    R[4*b+a][j] += coef
        return R,auxiliary
    raise ValueError('Unsupported presentation '+kind)


def relative_automorphism_equations(R, D, H):
    """Return the 60 relation-preservation equations at a chosen coefficient point.

    For symbolic H these are polynomial equations in its 16 entries; det(H)
    must additionally be inverted, or a variable v with v*det(H)=1 appended.
    This function works for exact field-valued H. The JSON gives the symbolic
    scheme formula without assuming a constant stabilizer dimension.
    """
    return multiply(multiply(D,tensor_square(H)),R)


def right_twist_matrix(R, H):
    return multiply(tensor_square(identity(4),inverse(H)),R)


def eighth_triple_seeds():
    seeds = {'3'+str(i)+str(j)+str(k): 'f'+str(i)+str(j)+str(k)
             for i, j, k in itertools.product(range(3), repeat=3)}
    seeds.update({str(i)+'333': 'g'+str(i) for i in range(3)})
    return seeds


def verify_sample(chart, sample):
    coordinates = chart['parameter_domain']['coordinates']
    env = {'omega':OMEGA,'zeta32':ZETA32}
    supplied = sample['parameters']
    assert set(supplied) <= set(coordinates)
    for p in coordinates:
        if p not in supplied:
            assert sample.get('unspecified_parameters_zero',False), ('missing parameter',chart['id'],p)
        env[p] = evaluate(supplied.get(p,'0'),env)
    for equation in chart['parameter_domain']['equations_zero']:
        assert not evaluate(equation,env), ('domain equation',chart['id'],equation)
    for nonzero in chart['parameter_domain']['nonzero']:
        assert evaluate(nonzero,env), ('domain nonzero',chart['id'],nonzero)
    nu = [evaluate(x,env) for x in chart['ordered_nakayama_eigenvalues']]
    spanning, auxiliary = build_presentation(chart['presentation'],env,nu,sample)
    if chart['id'] == 'eighth_triple_ternary_extension':
        # The first three relations modulo t are the right contractions of f.
        words = list(itertools.product(range(3), repeat=2))
        contractions = [spanning[4*i+j][:3] for i, j in words]
        ranks = {'ternary_right_contraction': rank(contractions),
                 'ternary_degree_four_relations': ternary_degree_four_rank(contractions)}
        assert ranks == {item['matrix']: item['rank'] for item in chart['rank_conditions']}
        auxiliary.update(ranks)

        # Independently recover the relation plane from the original quartic.
        tensor = cyclic_tensor(eighth_triple_seeds(), nu, env)
        gram = flatten_quartic(tensor)
        assert rank(gram) == 6 and rank([r+f for r, f in zip(spanning, gram)]) == 6
        auxiliary['original_quartic_relation_space_checked'] = True
    R,D,pivots = relation_pivot_chart(spanning)
    mu_rank = rank(degree_three_matrix(R))
    assert mu_rank == 44, ('degree-three rank',chart['id'],mu_rank)
    H = zero_matrix(4,4)
    for j,v in enumerate(nu):
        H[j][j] = v
    assert all(nu) and is_zero(relative_automorphism_equations(R,D,H)), ('Nakayama does not preserve relations',chart['id'])
    Rt = right_twist_matrix(R,H)
    Dt = multiply(D,tensor_square(identity(4),H))
    assert is_zero(multiply(Dt,Rt))
    assert rank(degree_three_matrix(Rt)) == 44
    # A nontrivial basis change, with the actual inverse on the annihilator.
    G = identity(4)
    G[0][1] = ONE
    G[1][2] = ONE
    image = multiply(tensor_square(G),Rt)
    image_D = multiply(Dt,tensor_square(inverse(G)))
    assert is_zero(multiply(image_D,image)) and rank(image) == 6
    if chart['id'] == 'cy_divergence_free_ore':
        shear = identity(4)
        for i,c in enumerate([1,2,3]):
            shear[i][3] = -FIELD.convert(c)
        assert is_zero(relative_automorphism_equations(R,D,shear))
        sheared = right_twist_matrix(R,shear)
        assert rank(degree_three_matrix(sheared)) == 44
        auxiliary['central_shear_aut_and_twist_verified'] = True
    return {'chart_id':chart['id'],'relation_rank':6,'degree_three_rank':44,
            'A3_dimension':20,'relative_aut_nakayama_checked':True,
            'right_twist_and_basis_change_checked':True,'pivot_chart':pivots,**auxiliary}


def verify_sources(atlas, root):
    for source in atlas['sources']:
        path = root/source['path']
        content = path.read_bytes()
        blob = hashlib.sha1(b'blob '+str(len(content)).encode()+b'\0'+content).hexdigest()
        assert blob == source['git_blob_sha'], ('source hash mismatch',source['path'])
    rows = list(csv.DictReader((root/'research/CLASSIFICATION_ATLAS.csv').open()))
    assert len(rows) == len(atlas['reference_spectra']) == 38
    for source,extracted in zip(rows,atlas['reference_spectra']):
        assert int(source['order']) == extracted['order']
        assert list(map(int,source['exponents'].split())) == extracted['exponents']
        assert source['operation'] == extracted['csv_operation']
        assert source['proof'] == extracted['csv_proof']
    return {'source_files':len(atlas['sources']),'all_pinned_blob_hashes_match':True,'csv_rows_match':38}


def verify_eighth_triple_factorization(chart):
    """Compare the quartic with a² E Nᵀ + N Eᵀ over every coefficient point."""
    # Both allowed roots are conjugate over Q. The coefficient identities have
    # rational coefficients in a and the independent f, theta and g entries.
    base = QQ.algebraic_field(exp(I*pi/4))
    coordinates = [p for p in chart['parameter_domain']['coordinates'] if p != 'a']
    field = base.frac_field(*coordinates)
    env = dict(zip(coordinates, field.gens))
    a = env['a'] = field.convert(base.unit, base)
    nu = [evaluate(e, env, field) for e in chart['ordered_nakayama_eigenvalues']]
    seeds = eighth_triple_seeds()
    tensor = cyclic_tensor(seeds, nu, env, field)
    relations = chart['presentation']['relations']
    words = [str(i)+str(j) for i, j in itertools.product(range(4), repeat=2)]
    columns = [[evaluate(r.get(w, '0'), env, field) for r in relations] for w in words]

    # Only constant multiples of the recorded twist and eigenvector equations
    # occur in the differences. Compare primitive generators in both directions.
    required = set()
    for i, left in enumerate(words):
        for j, right in enumerate(words):
            diff = tensor.get(left+right, field.zero)
            for h in range(3):
                diff -= a**2*columns[i][h]*columns[j][h+3] + columns[i][h+3]*columns[j][h]
            if diff:
                assert diff.denom.is_ground
                required.add(diff.numer.monic())
    supplied = set()
    for equation in chart['parameter_domain']['equations_zero']:
        if 'omega' not in expression_names(equation):
            value = evaluate(equation, env, field)
            assert value and value.denom.is_ground
            supplied.add(value.numer.monic())
    assert required == supplied and len(required) == 30
    return {'chart_id':chart['id'], 'quartic_entries_checked':len(words)**2,
            'defining_equations_recovered':len(required)}


def verify_repeated22(atlas):
    """Check the ten normal-form families, their root coverage and exceptional points."""
    by_id = {c['id']: c for c in atlas['charts']}
    prefix = 'eighth_two_planes_'
    families = ('F', 'G', 'H', 'J', 'K', 'M', 'Q', 'V', 'E',
                'quantum_finite', 'quantum_infinity')
    rows = [r for r in atlas['reference_spectra'] if r['id'] in ('ref_23', 'ref_30')]
    for row in rows:
        assert set(row['chart_ids']) == {prefix+family for family in families}
        for family in families:
            chart = by_id[prefix+family]
            coordinate = 'h' if family in ('Q', 'V') else 'a'
            choices = chart['finite_root_choices'][coordinate]
            order = 16 if coordinate == 'h' else 8
            assert {evaluate(v, {'omega':OMEGA}) for v in choices} == {
                OMEGA**(16//order*j) for j in range(1, order, 2)}
            expected = {OMEGA**(2*j) for j in row['exponents']}
            specializations = [s['root_values'][coordinate] for s in row['chart_specializations']
                               if s['chart_id'] == chart['id']]
            matching = set()
            for value in choices:
                env = {'omega':OMEGA, coordinate:evaluate(value, {'omega':OMEGA})}
                if {evaluate(e, env) for e in chart['ordered_nakayama_eigenvalues']} == expected:
                    matching.add(value)
            assert matching == set(specializations)

    # Apply the original PBW rules after sending the atlas letters to the
    # Nakayama eigenvectors. Work with an indeterminate h, including both signs.
    from verify_qv import rules
    base = QQ.algebraic_field(exp(I*pi/8))
    field = base.frac_field('h')
    h, = field.gens
    omega = field.convert(base.unit, base)
    i = omega**4
    for family in ('Q', 'V'):
        change = [[1,0,0,0], [0,1,0,0], [0,0,1,1], [0,0,i,-i]]
        if family == 'V':
            change[0][0], change[1][0] = 2, -1
        original = rules(family, h)
        for relation in by_id[prefix+family]['presentation']['relations']:
            normal = {}
            for word, coefficient in relation.items():
                v = evaluate(coefficient, {'h':h, 'omega':omega}, field)
                source, target = map(int, word)
                for r, s in itertools.product(range(4), repeat=2):
                    value = v*change[r][source]*change[s][target]
                    for term, multiplier in original.get((r,s), {(r,s):1}).items():
                        normal[term] = normal.get(term, field.zero)+value*multiplier
            assert not any(normal.values()), ('Q/V eigenbasis', family, relation)

    # In the affine quantum family both quadratic roots pass degree three.
    # Reconstruct all degree-four relation insertions to detect the jump to 36.
    finite = by_id[prefix+'quantum_finite']
    exclusions = finite['parameter_domain']['nonzero']
    assert set(exclusions) == {'l-1', 'l**2-6*l+1'}
    sqrt2 = OMEGA**2+OMEGA**(-2)
    assert sqrt2**2 == FIELD.convert(2)
    dimensions = []
    for l in [3+2*sqrt2, 3-2*sqrt2]:
        env = {'a':OMEGA**2, 'l':l}
        nu = [evaluate(e, env) for e in finite['ordered_nakayama_eigenvalues']]
        tensor = cyclic_tensor(finite['presentation']['seeds'], nu, env)
        F = transpose(flatten_quartic(tensor))
        pivots = dm(F).rref()[1]
        assert len(pivots) == 6
        relations = [[row[k] for k in pivots] for row in F]
        assert rank(degree_three_matrix(relations)) == 44
        columns = {}
        for slot, left_size in enumerate((1, 4, 16)):
            right_size = 16//left_size
            for left, right, word, j in itertools.product(range(left_size), range(right_size),
                                                          range(16), range(6)):
                if value := relations[word][j]:
                    row = (16*left+word)*right_size+right
                    column = 96*slot+6*(left*right_size+right)+j
                    columns[row, column] = value
        dimensions.append(256-DomainMatrix.from_dok(columns, (256,288), FIELD).rank())
    assert dimensions == [36,36]
    return {'root_specializations_cover_both_rows':True, 'Q_V_eigenbasis_symbolic':True,
            'quantum_excluded_degree_four_dimensions':dimensions}


def verify_signed_invertible_pencils(atlas):
    """Recover both RP2 blocks and their signed cyclic quartic over the full charts."""
    from sympy import Matrix, cancel, diag, eye, rem, zeros

    charts = {chart['id']:chart for chart in atlas['charts']}
    reports = {}
    even_words = [0,1,4,5,10,11,14,15]
    mixed_words = [2,3,6,7,8,12,9,13]  # VU rows retain the UV index order.
    J = Matrix([[0,1],[-1,0]])
    for kind in ['secant','tangent']:
        chart = charts['signed_two_planes_invertible_'+kind]
        domain = chart['parameter_domain']
        field = QQ.frac_field(*domain['coordinates'])
        env = dict(zip(domain['coordinates'],field.gens))

        def value(expr):
            return field.to_sympy(evaluate(expr,env,field))

        if kind == 'secant':
            k,a,c = map(value,['k','a','c'])
            b = (k+1)*a
            E, Ep = eye(4)[:,[0,3]], eye(4)[:,[1,2]]
            H = Matrix([[1,1],[k,k+1]])
            expected_equation = (k+1)*c**2-(2*k+1)*(2*(k+1)*a**2-1)
            assert list(map(value,domain['equations_zero'])) == [expected_equation.expand()]
            excluded = [k,k+1,2*(k+1)*a**2+k,a**2-1]
            expected_det = -(2*(k+1)*a**2+k)/(k+1)
        else:
            b = value('b')
            a,c = (b**2+1)/(2*b),0
            E = eye(4)[:,0].row_join(eye(4)[:,1]+eye(4)[:,2])
            Ep = eye(4)[:,0].row_join(eye(4)[:,1]-eye(4)[:,2])
            H = diag(-1,1)
            assert not domain['equations_zero']
            excluded = [b,2*b**2+1,b**2-1]
            expected_det = -(2*b**2+1)
        assert list(map(value,domain['nonzero'])) == [f.expand() for f in excluded]

        def vanishes(expr):
            numerator = cancel(expr).as_numer_denom()[0]
            if kind == 'secant' and numerator != 0:
                return rem(numerator,expected_equation,c) == 0
            return numerator == 0

        F = Matrix([[0,a,-a,1],[a,c,-1,b],[-a,-1,-c,-b],[1,b,-b,0]])
        cross = E*H*Ep.T
        G = Matrix(4,4,lambda m,n:-cross[2*(m%2)+n//2,2*(m//2)+n%2])
        L, D = F.col_join(G.T), (E*J).col_join(-Ep*H.T)
        assert vanishes(F.det()-expected_det)
        assert vanishes(G.det()-(-k*(k+1) if kind=='secant' else -1))
        assert D.rank() == 2 and (E*J).rank() == 2
        R = zeros(16,6)
        for j,relation in enumerate(chart['presentation']['relations']):
            for word,coefficient in relation.items():
                R[4*int(word[0])+int(word[1]),j] = value(coefficient)
        assert (R[even_words,:4]-L).applyfunc(cancel).is_zero_matrix
        assert (R[mixed_words,4:]-D).applyfunc(cancel).is_zero_matrix
        assert R[even_words,4:].is_zero_matrix and R[mixed_words,:4].is_zero_matrix

        # Multiplication by det(F), a unit on the entire chart, removes
        # all inverse-matrix denominators, including on the ramified c=0 fibers.
        scaled_gram = zeros(16)
        for words,block in [(even_words,L*F.adjugate()*L.T),(mixed_words,F.det()*D*J*D.T)]:
            for i,j in itertools.product(range(8),repeat=2):
                scaled_gram[words[i],words[j]] = block[i,j]
        nu = list(map(value,chart['ordered_nakayama_eigenvalues']))
        for i,j,l,m in itertools.product(range(4),repeat=4):
            assert vanishes(scaled_gram[4*m+i,4*j+l]+nu[m]*scaled_gram[4*i+j,4*l+m])
        reports[kind] = {'even_rank':4,'mixed_rank':2,'RP2_relation_and_cyclic_identities':True}
    return reports


def verify_fourth_mixed_planes(atlas):
    """Prove pure rank four and mixed rank two throughout each extracted family."""
    prefix = 'fourth_two_planes_mixed_'
    base = QQ.algebraic_field(exp(I*pi/8))
    pure = ['00','01','10','11','22','23','32','33']
    mixed = ['02','03','12','13','20','30','21','31']
    reports = {}
    for chart in atlas['charts']:
        if not chart['id'].startswith(prefix):
            continue
        finite = chart['finite_root_choices']
        free = [p for p in chart['parameter_domain']['coordinates'] if p not in finite]
        assert len(free) <= 1
        field = base.frac_field(free[0] if free else 'x')
        omega = field.convert(base.unit, base)
        env = {'omega':omega, **dict(zip(free, field.gens))}
        for choice in itertools.product(*finite.values()):
            env.update({p:evaluate(v, env, field) for p, v in zip(finite, choice)})
            evaluate_here = lambda expr: evaluate(expr, env, field)
            nu = list(map(evaluate_here, chart['ordered_nakayama_eigenvalues']))
            tensor = cyclic_tensor(chart['presentation']['seeds'], nu, env, field)
            assert all(not tensor.get(u+v,field.zero) and not tensor.get(v+u,field.zero)
                       for u, v in itertools.product(pure,mixed))
            # All denominators and all common maximal principal minor zeros
            # must be excluded by the stated open set. Over one parameter the
            # gcd suffices. For alternating and symmetric matrices, a matrix
            # of rank r always has a nonzero principal minor of order r.
            allowed = field.one
            for item in chart['parameter_domain']['nonzero']:
                allowed *= evaluate_here(item)
            for value in tensor.values():
                assert not allowed.numer**max(1,value.denom.degree()) % value.denom
            for words, target, sign in ((pure,4,-1), (mixed,2,1)):
                matrix = DomainMatrix([[tensor.get(u+v, field.zero) for v in words]
                                       for u in words], (8,8), field)
                assert (matrix-matrix.transpose().scalarmul(field.convert(sign))).is_zero_matrix
                assert matrix.rank() == target
                common = field.zero.numer
                for indices in itertools.combinations(range(8), target):
                    indices = list(indices)
                    determinant = matrix.extract(indices,indices).det()
                    common = common.gcd(determinant.numer)
                    if common.is_ground and common:
                        break
                assert common and not allowed.numer**max(1,common.degree()) % common
        reports[chart['id']] = {'pure_rank':4, 'mixed_rank':2,
                                'finite_specializations':len(list(itertools.product(*finite.values())))}
    assert len(reports) == 6
    return reports


def verify_filtered_coefficient_identities(atlas):
    """Check FH2 as identities over a rational function field, not samples.

    Reconstruct the complete quartic from its stored cyclic seeds. Its even
    blocks must give the stated T,V,F0,Q,J and Schur complement equations.
    Primitive polynomial generators are compared after clearing only nonzero
    scalar/root and h denominators. The all-parameter AS implication remains
    the independent filtered PBW theorem cited by these charts.
    """
    reports = []
    for chart in atlas['charts']:
        if not chart['id'].startswith('filtered_hyperplane_'):
            continue
        info = chart['coefficient_condition_description']
        epsilon = int(chart['ordered_nakayama_eigenvalues'][0])
        names = [p for p in chart['parameter_domain']['coordinates'] if p != 'i']
        base = QQ.algebraic_field(I)
        field = base.frac_field(*names)
        env = dict(zip(names, field.gens))
        env['i'] = field.from_sympy(I)
        ev = lambda e: evaluate(e, env, field)

        def matrix(rows):
            return DomainMatrix([[ev(x) for x in row] for row in rows],
                                (len(rows), len(rows[0])), field)

        tensor = {}
        for word, expression in chart['presentation']['seeds'].items():
            value = ev(expression)
            for _ in range(4):
                if word in tensor:
                    assert tensor[word] == value, ('symbolic cyclic consistency', chart['id'], word)
                tensor[word] = value
                value *= -int(chart['ordered_nakayama_eigenvalues'][int(word[-1])])
                word = word[-1]+word[:-1]
            assert tensor[word] == value

        def block(left, right):
            return DomainMatrix([[tensor.get(u+v, field.zero) for v in right] for u in left],
                                (len(left), len(right)), field)

        ww = ['00','01','10','11']
        wz, zw = ['02','12'], ['20','21']
        F0 = block(ww,ww)
        T, minus_epsilon_V = block(ww,wz), block(ww,zw)
        V = minus_epsilon_V.scalarmul(field.convert(-epsilon))
        Q, J, P, Kbinv = [matrix(info[k]) for k in
                         ['Q','J','P_kernel_columns','Kb_inverse']]
        q = DomainMatrix([[v] for row in Q.to_list() for v in row], (4,1), field)
        assert P.rank() == 3 and P.transpose().matmul(q).is_zero_matrix
        fixed_rows = [0,2,3] if 'diagonal' in chart['id'] else [0,1,2]
        fixed_pivot = P.extract(fixed_rows,[0,1,2]).det()
        assert fixed_pivot in [field.one,-field.one]
        assert Q.det() == field.convert(epsilon)
        assert (block(ww,['22'])-q).is_zero_matrix
        assert (block(ww,['33'])+q).is_zero_matrix
        Kz = block(wz,wz)
        assert (J.matmul(Kz)+Q.transpose()).is_zero_matrix
        Kb = Kz.scalarmul(field.convert(-epsilon))
        identity2 = DomainMatrix([[field.one,field.zero],[field.zero,field.one]],(2,2),field)
        assert (Kb.matmul(Kbinv)-identity2).is_zero_matrix
        B = (-J).vstack(identity2)
        assert (block(wz+zw,wz+zw)-B.matmul(Kb).matmul(B.transpose())).is_zero_matrix
        first = P.transpose().matmul(T-V.matmul(J.transpose()).scalarmul(field.convert(epsilon)))
        second = P.transpose().matmul(F0-V.matmul(Kbinv).matmul(V.transpose())).matmul(P)

        def primitives(values):
            return {str(v.numer.monic()) for v in values if v}

        required = primitives([v for m in [first,second] for row in m.to_list() for v in row])
        supplied = primitives([ev(e) for e in chart['parameter_domain']['equations_zero']])
        assert required == supplied, ('FH2 polynomial generators differ',chart['id'])
        reports.append({'chart_id':chart['id'],'symbolic_quartic_blocks_and_FH2':True,
                        'coefficient_field':'QQ(i)(all non-root chart coordinates)',
                        'kernel_basis_fixed_minor':str(field.to_sympy(fixed_pivot)),
                        'nonzero_polynomial_generators':len(required)})
    return reports


def all_expressions(presentation):
    kind = presentation['kind']
    if kind == 'six_quadratic_relations':
        return [v for r in presentation['relations'] for v in r.values()]
    if kind == 'twisted_cyclic_quartic':
        return list(presentation['seeds'].values())
    if kind == 'central_cubic_extension':
        return list(presentation['cubic_coefficients'].values())+[presentation['volume_coefficient']]
    if kind == 'fixed_automorphism_twist':
        return all_expressions(presentation['base_presentation'])+[v for row in presentation['column_image_matrix'] for v in row]
    if kind == 'commutative_quadratic_dual':
        return []
    raise ValueError(kind)


def verify_structure(atlas):
    assert atlas['schema_version'] == 1
    charts = {c['id']:c for c in atlas['charts']}
    assert len(charts) == len(atlas['charts'])
    gaps = atlas['unextracted_branches']
    refs = atlas['reference_spectra']
    assert len(refs) == 38
    for c in charts.values():
        coords = c['parameter_domain']['coordinates']
        assert len(coords) == len(set(coords)) and not {'omega','zeta32'}&set(coords)
        expressions = all_expressions(c['presentation'])+c['ordered_nakayama_eigenvalues']
        expressions += c['parameter_domain']['equations_zero']+c['parameter_domain']['nonzero']
        for e in expressions:
            assert expression_names(e) <= set(coords)|{'omega'}, (c['id'],e)
        assert c['samples']
    used = set()
    for r in refs:
        assert set(r['chart_ids']) <= charts.keys()
        used.update(r['chart_ids'])
        assert set(r['gap_ids']) <= gaps.keys()
        complete = r['coefficient_extraction_status'] == 'complete_from_cited_sources'
        assert not complete or (r['chart_ids'] and not r['gap_ids'])
        assert complete or r['gap_ids']
        assert {s['chart_id'] for s in r['chart_specializations']} == set(r['chart_ids'])
        expected = [OMEGA**(16//r['order']*j) for j in r['exponents']]
        for s in r['chart_specializations']:
            env = {'omega':OMEGA}
            env.update({p:evaluate(e,env) for p,e in s['root_values'].items()})
            got = [evaluate(e,env) for e in charts[s['chart_id']]['ordered_nakayama_eigenvalues']]
            assert sorted(map(str,got)) == sorted(map(str,expected)), ('wrong spectral specialization',r['id'],s)
    assert used == charts.keys(), ('orphan coefficient chart',charts.keys()-used)
    for cover in atlas.get('normalization_covers',{}).values():
        assert set(cover['cover_chart_ids']) <= charts.keys()
        if 'base_chart_id' in cover:
            assert cover['base_chart_id'] in charts
    actual = {'reference_rows':len(refs),'direct_proof_files':len({r['csv_proof'] for r in refs}),
        'coefficient_charts':len(charts),'complete_reference_presentations':sum(r['coefficient_extraction_status']=='complete_from_cited_sources' for r in refs),
        'partial_reference_presentations':sum(r['coefficient_extraction_status']=='partial' for r in refs),
        'unextracted_reference_presentations':sum(r['coefficient_extraction_status']=='not_extracted' for r in refs),
        'unextracted_branch_groups':len(gaps)}
    assert actual == atlas['counts']
    assert not atlas['status']['all_38_coefficient_presentations_extracted']
    assert not atlas['status'].get('transcription_certifies_all_moduli_components', False)
    assert atlas['degree_three_check']['sufficient_for_AS_regular'] is False
    return actual


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--atlas',type=Path,default=DEFAULT_ATLAS)
    parser.add_argument('--source-root',type=Path)
    parser.add_argument('--chart',action='append',default=[])
    parser.add_argument('--structure-only',action='store_true')
    args = parser.parse_args()
    atlas = json.loads(args.atlas.read_text())
    counts = verify_structure(atlas)
    filtered_report = verify_filtered_coefficient_identities(atlas)
    eighth_triple = next(c for c in atlas['charts'] if c['id']=='eighth_triple_ternary_extension')
    eighth_report = verify_eighth_triple_factorization(eighth_triple)
    repeated22_report = verify_repeated22(atlas)
    fourth_mixed = verify_fourth_mixed_planes(atlas)
    signed_pencils = verify_signed_invertible_pencils(atlas)
    source_report = verify_sources(atlas,args.source_root) if args.source_root else {'status':'not_requested'}
    selected = [c for c in atlas['charts'] if not args.chart or c['id'] in args.chart]
    assert not args.chart or set(args.chart) == {c['id'] for c in selected}
    reports = []
    if not args.structure_only:
        for c in selected:
            for n,sample in enumerate(c['samples']):
                report = verify_sample(c,sample)
                report['sample_index'] = n
                reports.append(report)
    scope = ('atlas structure and symbolic coefficient identities; finite sample checks not run' if args.structure_only else
             'atlas structure, symbolic coefficient identities and exact finite samples; not all-parameter regularity or global completeness')
    result = {'status':'PASS','scope':scope,
              'counts':counts,'source_verification':source_report,'sample_field':'QQ(zeta32), omega=zeta32^2',
              'samples_checked':len(reports),'sample_reports':reports,
              'filtered_all_coefficient_identities':filtered_report,
              'eighth_triple_all_coefficient_identity':eighth_report,
              'eighth_two_planes_checks':repeated22_report,
              'fourth_two_planes_uniform_block_ranks':fourth_mixed,
              'signed_two_planes_invertible_pencils':signed_pencils,
              'remaining_coefficient_extraction_complete':False,
              'all_moduli_components_determined':atlas['status']['all_moduli_components_determined'],
              'transcription_certifies_all_moduli_components':False}
    print(json.dumps(result,ensure_ascii=False,indent=2))


if __name__ == '__main__':
    main()
