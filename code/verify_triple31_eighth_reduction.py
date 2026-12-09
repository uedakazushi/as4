#!/usr/bin/env python3
"""Exact tensor and fifth-syzygy identities at the semisimple 3+1 eighth-root wall."""
import itertools
import json
from pathlib import Path

import sympy as s
from verify_triple31_ore import tensor


def main():
    a=s.symbols('a')
    modulus=a**4+1
    def red(value):
        return s.rem(s.Poly(s.expand(value),a),s.Poly(modulus,a)).as_expr()
    words3=list(itertools.product(range(3),repeat=3))
    f=dict(zip(words3,s.symbols('f0:27')))
    g=s.Matrix(s.symbols('g0:3'))
    def build(coeff,vector):
        w=tensor(a,coeff)
        for j,value in enumerate(vector):
            for word,factor in [((j,3,3,3),1),((3,j,3,3),a),
                                ((3,3,j,3),a*a),((3,3,3,j),a**3)]:
                w[word]=w.get(word,0)+factor*value
        return w
    w=build(f,g)
    eigen=(a,a,a,-a)
    for word in itertools.product(range(4),repeat=4):
        assert red(w.get(word,0)+eigen[word[0]]*w.get(word[1:]+word[:1],0))==0
    pairs=list(itertools.product(range(3),repeat=2))
    R=s.Matrix(9,3,lambda row,col:f[pairs[row]+(col,)])
    L=s.Matrix(9,3,lambda row,col:f[(col,)+pairs[row]])
    M=(-a**3*R).row_join(a*a*L).col_join((a*a*g.T).row_join(a**3*g.T))
    even=pairs+[(3,3)]
    odd=[(j,3) for j in range(3)]+[(3,j) for j in range(3)]
    F=s.Matrix(16,16,lambda row,col:w.get((even+odd)[row]+(even+odd)[col],0))
    expected=s.zeros(16)
    expected[:10,10:]=M
    expected[10:,:10]=-a*a*M.T
    assert (F-expected).applyfunc(red)==s.zeros(16)

    # The only rank-(2,2), full-support hyperplane chart surviving the
    # immediate yt/ty relation-cycle obstruction.
    A,B,C,D=s.symbols('A B C D')
    candidate={(0,0,2):A,(0,2,2):B,(0,1,2):C,(0,2,1):D,(1,0,2):-a*a*D}
    support=[word for word in words3 if word[0] in (0,1) and word[2] in (1,2)]
    unknown=s.symbols('u0:'+str(len(support)))
    general=dict(zip(support,unknown))
    equations=[red(general.get((1,i,j),0)+a*a*general.get((i,j,1),0))
               for i,j in pairs]
    kernel_matrix,_=s.linear_eq_to_matrix(equations,unknown)
    pivot_columns=kernel_matrix.rref()[1]
    pivot_rows=kernel_matrix.T.rref()[1]
    assert len(pivot_columns)==len(pivot_rows)==8
    kernel_minor=s.factor(kernel_matrix[list(pivot_rows),list(pivot_columns)].det())
    assert s.gcd(s.Poly(kernel_minor,a),s.Poly(modulus,a)).degree()==0
    # Constant triangular elimination, with no parameter-dependent pivots.
    solution=s.linsolve(equations,unknown)
    assert len(solution)==1
    solved=next(iter(solution))
    free=set().union(*(v.free_symbols for v in solved))-{a}
    assert len(free)==4
    assert all(red(e.subs({u:candidate.get(word,0) for u,word in zip(unknown,support)}))==0
               for e in equations)
    # linsolve may work before a^4=-1 reduction; the result must be checked
    # in the exact quotient and have exactly the displayed four supports.
    for word,value in zip(support,solved):
        if word not in candidate:
            assert red(value)==0

    wc=build(candidate,[0,1,0])
    rows=[(2,3,1),(3,3,3),(1,3,0),(1,0,2),(2,3,0)]
    minor=s.Matrix(5,5,lambda row,col:wc.get((col,)+rows[row],0) if col<4
                   else int(rows[row]==(2,3,0)))
    determinant=red(minor.det())
    assert determinant in (D**3,-D**3)

    # A relation matrix independently checks the six displayed relations.
    allpairs=list(itertools.product(range(4),repeat=2))
    rels=[{(2,3):1},{(3,0):1},{(1,3):1,(3,1):a},
          {(3,3):1,(0,2):-a*D},
          {(0,0):A,(0,2):B,(0,1):C,(1,0):-a*a*D},
          {(0,2):A,(2,2):B,(1,2):C,(2,1):D}]
    relmat=s.Matrix(16,6,lambda row,col:rels[col].get(allpairs[row],0))
    pivots=[allpairs.index(pair) for pair in ((2,3),(3,0),(1,3),(3,3),(1,0),(2,1))]
    assert red(relmat[pivots,:].det())==-a*a*D*D
    Fc=s.Matrix(16,16,lambda row,col:wc.get(allpairs[row]+allpairs[col],0))
    coefficients=relmat[pivots,:].inv()*Fc[pivots,:]
    difference=Fc-relmat*coefficients
    for value in difference:
        numerator,denominator=s.cancel(value).as_numer_denom()
        assert red(numerator)==0
        assert denominator.free_symbols <= {a,D}
        assert len(s.Poly(denominator,a,D).terms())==1

    result={'status':'PASS','scope':'Semisimple diag(a,a,a,-a), a^4=-1',
            'tensor_coefficients':30,'cyclic_equations':256,
            'flattening':'M=[-a^3 R,a^2 L; a^2 g^T,a^3 g^T], Mprime=-a^2 M^T',
            'degenerate_chart':'f=Axxz+Bxzz+Cxyz+D xzy-a^2D yxz; D != 0',
            'kernel_rank_eight_minor':str(kernel_minor),
            'fifth_syzygy':'ztx','five_by_five_minor':str(determinant),
            'relation_basis_minor':str(-a*a*D*D),
            'conclusion':'Both cubic outer contractions have rank3; t is normal and theta g=-a^2g',
            'limitations':'Regularity of t and A/(t), existence and orbit classification for g!=0, and nonsemisimple boundary remain unresolved.'}
    path=Path(__file__).resolve().parents[1]/'certificates/triple31_eighth_reduction_certificate.json'
    path.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: triple31 eighth-root tensor and uniform fifth-syzygy obstruction')


if __name__=='__main__':
    main()
