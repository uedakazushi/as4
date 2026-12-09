#!/usr/bin/env python3
"""Uniform Schur branches and full centralizer orbits for Jordan type (4)."""
import itertools
import json
from pathlib import Path

import sympy as s
from verify_unipotent_untwist import WORDS, MARKERS, INDEX, invariant_basis, flatten, jordan
from verify_triple31_jordan import act


def main():
    c = s.symbols('c0:12')
    c0,c1,c2,c3,c4,c5,c6,c7,c8,c9,c10,c11 = c
    B = invariant_basis((4,), s.S.One)
    F = flatten(B, c).subs({c9: 1, c11: 0})
    pairs = list(itertools.product(range(4), repeat=2))
    columns = []
    for i in range(4):
        for j in range(i+1, 4):
            v = s.zeros(16, 1)
            v[pairs.index((i,j))], v[pairs.index((j,i))] = 1, -1
            columns.append(v)
    for i in range(4):
        for j in range(i, 4):
            v = s.zeros(16, 1)
            v[pairs.index((i,j))] = v[pairs.index((j,i))] = 1
            columns.append(v)
    P = s.Matrix.hstack(*columns)
    T = P.inv() * F * P.inv().T
    assert T == T.T
    K, L, M = T[:6,:6], T[6:,:6], T[6:,6:]
    assert s.factor(K.det()) == -1
    E = (M - L*K.inv()*L.T).applyfunc(s.factor)
    equations = list(dict.fromkeys(e for e in E if e != 0))
    assert len(equations) == 14
    # Four unlocalized constraints used to split EVERY possible field point.
    required = [2*c10*c8, c6*(3*c10+4*c8)/8,
                (36*c10**2+144*c10*c8+8*c3+3*c6+140*c8**2)/8,
                -(12*c10**2+32*c10*c8+c6+8*c7+20*c8**2)/16]
    for r in required:
        assert any(s.expand(e-r) == 0 for e in equations)
    branches = {
      'A': {c8:0,c6:0,c7:-s.Rational(3,2)*c10**2,c3:-s.Rational(9,2)*c10**2,
            c2:c5,c1:s.Rational(27,4)*c10**4-6*c10*c5,c0:c5**2/c10},
      'B': {c10:0,c6:0,c7:-s.Rational(5,2)*c8**2,c3:-s.Rational(35,2)*c8**2,
            c2:s.Rational(50,3)*c8**3,c1:s.Rational(125,12)*c8**4-5*c5*c8,
            c0:s.Rational(25,3)*c5*c8**2-s.Rational(625,18)*c8**5},
      'C': {c10:0,c8:0,c6:0,c7:0,c3:0,c1:0,c2:0},
      'D': {c10:0,c8:0,c6:0,c7:0,c3:0,c1:0,c5:-2*c2}}
    for sub in branches.values():
        assert all(s.factor(e.subs(sub, simultaneous=True)) == 0 for e in E)

    # Necessity certificates after the four elementary constraints. Only
    # c10 (branch A) or c8 (branch B) is divided by, with nonzero hypothesis.
    partialA = {k:v for k,v in branches['A'].items() if k in (c8,c6,c7,c3)}
    partialB = {k:v for k,v in branches['B'].items() if k in (c10,c6,c7,c3)}
    partialCD = {c10:0,c8:0,c3:-s.Rational(3,8)*c6,c7:-c6/8}
    residual = {}
    for name, sub in [('A',partialA),('B',partialB),('CD',partialCD)]:
        residual[name] = [s.factor(e.subs(sub, simultaneous=True)) for e in equations]
    assert residual['A'][1] == c10*(c2-c5)
    assert residual['B'][1] == 2*c8*(3*c2-50*c8**3)
    assert residual['CD'][1] == -3*c6**2/16
    for name in ['A','B']:
        sub = branches[name]
        without_c0 = {k:v for k,v in sub.items() if k != c0}
        left = s.factor(equations[0].subs(without_c0, simultaneous=True))
        multiplier = 6*c10 if name == 'A' else 10*c8
        assert s.expand(left - multiplier*(c0-sub[c0])) == 0
        without_c1_c0 = {k:v for k,v in sub.items() if k not in (c0,c1)}
        left = s.factor(equations[3].subs(without_c1_c0, simultaneous=True))
        assert s.expand(left - (c1-sub[c1])) == 0
    finalCD = [s.factor(e.subs(c6,0)) for e in residual['CD']]
    assert finalCD[0] == -2*c2*(2*c2+c5)
    assert finalCD[3] == c1
    assert all(e in (0,finalCD[0],c1,-c1/2) for e in finalCD)

    # Compute the whole tensor action, retaining c11 to detect accidental
    # use of a special chart during the coordinate transformation.
    N = jordan((4,))
    u,v = s.symbols('u v')
    Q = s.eye(4) + u*N**2 + v*N**3
    vector = B*s.Matrix(c)
    f = {w:vector[i] for i,w in enumerate(WORDS) if vector[i] != 0}
    transformed = act(f,[Q]*4)
    action = [s.expand(transformed.get(tuple(map(int,w)),0)) for w in MARKERS['1']]
    expected = [c0+4*c10*u**2+4*c2*u-3*c6*v/2,
                c1+4*c11*u**2+(2*c3+c6+2*c7)*u,
                c2+2*c10*u,c3+2*c11*u,c4-c6*u+(6*c10+12*c8)*v,
                c5+(2*c10+8*c8)*u,c6,c7+2*c11*u,c8,c9,c10,c11]
    assert all(s.expand(a-b)==0 for a,b in zip(action,expected))
    rebuilt = B*s.Matrix(action)
    assert all(s.expand(transformed.get(w,0)-rebuilt[i])==0 for i,w in enumerate(WORDS))
    normalizers = {'A':{u:-c5/(2*c10),v:-c4/(6*c10)},
                   'B':{u:-c5/(8*c8),v:-c4/(12*c8)},
                   'C':{u:0,v:0},'D':{u:-c0/(4*c2),v:0}}
    canonical, stabilizers = {}, {}
    for name, sub in branches.items():
        coords = s.Matrix(c).subs({**sub,c9:1,c11:0}, simultaneous=True)
        shifted = s.Matrix(action).subs({**sub,c9:1,c11:0}, simultaneous=True)
        representative = shifted.subs(normalizers[name], simultaneous=True).applyfunc(s.factor)
        target = coords.subs({c4:0,c5:0} if name in ['A','B'] else
                            {c0:0} if name=='D' else {}, simultaneous=True)
        assert representative == target
        delta = (shifted-coords).applyfunc(s.factor)
        if name == 'A':
            assert delta[5] == 2*c10*u and delta[4] == 6*c10*v
            assert delta.subs({u:0,v:0}) == s.zeros(12,1)
            stabilizers[name] = 'u=v=0; Gm x Ga'
        elif name == 'B':
            assert delta[5] == 8*c8*u and delta[4] == 12*c8*v
            assert delta.subs({u:0,v:0}) == s.zeros(12,1)
            stabilizers[name] = 'u=v=0; Gm x Ga'
        elif name == 'C':
            assert delta == s.zeros(12,1)
            stabilizers[name] = 'all u,v; Gm x Ga^3'
        else:
            assert delta[0] == 4*c2*u
            assert delta.subs(u,0) == s.zeros(12,1)
            stabilizers[name] = 'u=0, v arbitrary; Gm x Ga^2'
        canonical[name] = list(map(str, representative))
    result = {'status':'PASS','antisymmetric_block_determinant':'-1',
              'schur_equations':list(map(str,equations)),
              'necessity_after_branch_split':{k:list(map(str,vs)) for k,vs in residual.items()},
              'branch_conditions':{'A':'c10 != 0','B':'c8 != 0','C':'c10=c8=c2=0',
                                   'D':'c10=c8=0, c2 != 0'},
              'full_centralizer_action':list(map(str,action)), 'canonical_coordinates':canonical,
              'stabilizers':stabilizers,'class_set':'two k*, k^3, and k* x k',
              'limitations':'PBW existence and centralizer completeness are proved in text; independent audit pending.'}
    out=Path(__file__).resolve().parents[1]/'certificates/quadruple_principal_orbits_certificate.json'
    out.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: four exhaustive rank branches, full tensor action, all principal-Jordan orbits and stabilizers')


if __name__ == '__main__':
    main()
