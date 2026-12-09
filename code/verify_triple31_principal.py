#!/usr/bin/env python3
"""All-parameter certificate for the principal triple-eigenvalue Jordan stratum."""
import itertools
import json
from pathlib import Path

import sympy as s
from verify_triple31_jordan import act


def main():
    words = list(itertools.product(range(3), repeat=3))
    pos = {word: i for i, word in enumerate(words)}
    N = s.Matrix([[0,1,0],[0,0,1],[0,0,0]])
    infinitesimal = s.zeros(27)
    for column, word in enumerate(words):
        for place in range(3):
            if word[place] > 0:
                out = list(word)
                out[place] -= 1
                infinitesimal[pos[tuple(out)], column] += 1
    c0,c1,c2,c3,c4,c5,c6 = coeff = s.symbols('c0:7')
    data = {'xxx':c0,'xxy':-c1-c3,'xxz':c2+2*c4+c5,'xyx':c1,
            'xyy':-c2-c4,'xyz':-c6,'xzx':c2,'xzy':c6,'yxx':c3,
            'yxy':-c4-c5,'yxz':c6,'yyx':c4,'yzx':-c6,'zxx':c5,
            'zxy':-c6,'zyx':c6}
    fv = s.Matrix([data.get(''.join('xyz'[i] for i in word),0) for word in words])
    basis = fv.jacobian(coeff)
    assert infinitesimal.rank() == 20 and basis.rank() == 7
    assert infinitesimal*basis == s.zeros(27,7)
    assert [fv[pos[(2,i,j)]].subs(c6,0) for i,j in itertools.product(range(3),repeat=2)] == [c5,0,0,0,0,0,0,0,0]

    alpha,b,d = s.symbols('alpha b d')
    theta = alpha*s.eye(3)+b*N+d*N*N
    cycle = s.zeros(27)
    for col,word in enumerate(words):
        for i in range(3):
            cycle[pos[(i,word[0],word[1])],col] += theta[i,word[2]]
    equations = (cycle-s.eye(27))*fv
    assert s.expand(equations[pos[(0,1,2)]]-c6*(1-alpha)) == 0
    original = [s.expand(x.subs({alpha:1,c6:1})) for x in equations if x != 0]
    reduced = [c2+2*c4,c5-b+2*c4,3*c1-(2*d-b*b),
               3*c3+3*b*c4-(2*b*b-d),(b*b-2*d)*(3*c4-b)]
    variables = (c5,c3,c2,c1,c4,b,d)
    # Polynomial ideals over Q: no parameter is inverted, so no exceptional
    # b,d,e value can be lost during this elimination.
    gb_original = s.groebner(original,*variables,order='lex')
    gb_reduced = s.groebner(reduced,*variables,order='lex')
    assert gb_original.polys == gb_reduced.polys

    e,c = s.symbols('e c')
    substitution = {c0:c,c1:(2*d-b*b)/3,c2:-2*e,
                    c3:-b*e+(2*b*b-d)/3,c4:e,c5:b-2*e,c6:1}
    f = fv.subs(substitution)
    obstruction = (b*b-2*d)*(3*e-b)
    residual = ((cycle.subs(alpha,1)-s.eye(27))*f).applyfunc(s.factor)
    assert set(residual) == {s.Integer(0),s.factor(obstruction/3)}
    pairs = list(itertools.product(range(3),repeat=2))
    R = s.Matrix(9,3,lambda row,col:f[pos[pairs[row]+(col,)]])
    L = s.Matrix(9,3,lambda row,col:f[pos[(col,)+pairs[row]]])
    rows = [pairs.index(pair) for pair in ((1,2),(0,2),(0,1))]
    assert R[rows,:].det() == L[rows,:].det() == 1

    h = b-2*e
    q = 2*e*e-2*b*e+(2*b*b-d)/3
    rules = {(1,0):{(0,1):1,(0,0):-h},
             (2,0):{(0,2):1,(0,1):-h,(0,0):q},
             (2,1):{(1,2):1,(0,2):4*e-b,(1,1):-e,(0,1):q-e*h,
                    (0,0):-c+(2*d-b*b)*h/3+2*e*q}}
    relations = s.zeros(3,9)
    for row,(lhs,rhs) in enumerate(rules.items()):
        relations[row,pairs.index(lhs)] = 1
        for pair,value in rhs.items():
            assert pair < lhs
            relations[row,pairs.index(pair)] -= value
    lead = [pairs.index(pair) for pair in rules]
    contraction_relations = L.T
    assert s.factor(contraction_relations[:,lead].det()) in (1,-1)
    multiplier = relations[:,lead]*contraction_relations[:,lead].inv()
    assert (relations-multiplier*contraction_relations).applyfunc(s.expand) == s.zeros(3,9)

    def normal(word):
        for i in range(len(word)-1):
            if word[i:i+2] in rules:
                return reduce_at(word,i)
        return {word:s.Integer(1)}

    def reduce_at(word,i):
        out = {}
        for pair,value in rules[word[i:i+2]].items():
            for term,coefficient in normal(word[:i]+pair+word[i+2:]).items():
                out[term] = out.get(term,0)+value*coefficient
        return {term:s.expand(value) for term,value in out.items() if s.expand(value)!=0}

    overlaps = [word for word in words if word[:2] in rules and word[1:] in rules]
    assert overlaps == [(2,1,0)]
    left,right = reduce_at(overlaps[0],0),reduce_at(overlaps[0],1)
    difference = {word:s.factor(left.get(word,0)-right.get(word,0))
                  for word in set(left)|set(right)
                  if s.expand(left.get(word,0)-right.get(word,0)) != 0}
    assert difference == {(0,0,0):s.factor(obstruction/3)}

    rho = s.symbols('rho',nonzero=True)
    u,v = s.symbols('u v')
    P = rho*(s.eye(3)+u*N+(v+u*u/2)*N*N)
    transformed = act(dict(zip(words,f)),[P,P,P])
    for word in words:
        change = 2*v*(b-3*e) if word == (0,0,0) else 0
        assert s.expand(transformed[word]-rho**3*(f[pos[word]]+change)) == 0
    assert P*N == N*P
    assert s.factor(P.det()) == rho**3
    unknown = s.Matrix(3,3,s.symbols('p0:9'))
    centralizer,_ = s.linear_eq_to_matrix(list(unknown*N-N*unknown),list(unknown))
    assert centralizer.rank() == 6

    result = {
        'status':'PASS',
        'scope':'a != 0, a^8 != 1, Nakayama diag(a exp(N),a^-3), N principal nilpotent',
        'invariant_tensor_dimension':7,
        'elimination':'Exact equality of two polynomial ideals over Q; no parameter localization',
        'sole_parameter_equation':'(b^2-2*d)*(3*e-b)=0',
        'outer_contraction_minors':[1,1],
        'quadratic_overlap':'zyx; discrepancy (b^2-2*d)*(3*e-b)*x^3/3',
        'centralizer_action':'c -> c+2*v*(b-3*e); b,d,e fixed',
        'orbit_representatives':['e=b/3; arbitrary b,d,c','d=b^2/2; c=0; 3*e != b'],
        'isomorphism_classes_fixed_a':'k^3 disjoint union (k times k*)',
        'automorphism_groups':['Gm^2 times Ga^2','Gm^2 times Ga'],
        'limitations':'Homological proof and exhaustiveness are in TRIPLE31_PRINCIPAL.tex; independent audit and other Jordan types remain.'
    }
    path = Path(__file__).resolve().parents[1]/'certificates/triple31_principal_certificate.json'
    path.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: principal triple31 all branches, PBW, orbits and stabilizers')


if __name__ == '__main__':
    main()
