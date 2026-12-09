#!/usr/bin/env python3
"""Finite identities for the curved extension theorem; literature input is explicit.

The classification and normal-extension theorems are read in the proof and
audit, not replaced by these finite symbolic checks.
"""
import itertools
import json
from pathlib import Path

import sympy as s
from verify_triple31_ore import tensor
from verify_triple31_subregular import normalizer, add, scale


def main():
    a,p,r,G=s.symbols('a p r G')
    def red(value):
        num,den=s.cancel(value).as_numer_denom()
        # All inverses in the symbolic quantum example are the known units.
        assert den.free_symbols <= {a,p,r}
        assert len(s.Poly(den,a,p,r).terms())==1
        return s.cancel(s.rem(s.Poly(num,a),s.Poly(a**4+1,a)).as_expr()/den)
    q=a*a/p
    f={(0,1,2):1,(0,2,1):-r,(1,0,2):-p,
       (1,2,0):p*q,(2,0,1):q*r,(2,1,0):-p*q*r}
    theta=s.diag(1/(p*q),p/r,q*r)
    assert red(theta[0,0]+a*a)==0
    triples=list(itertools.product(range(3),repeat=3))
    for word in triples:
        assert red(f.get(word,0)-theta[word[0],word[0]]*
                   f.get(word[1:]+word[:1],0))==0
    w=tensor(a,f)
    for word,factor in [((0,3,3,3),1),((3,0,3,3),a),
                        ((3,3,0,3),a*a),((3,3,3,0),a**3)]:
        w[word]=factor*G
    # Order z > y > x > t. All replacements strictly decrease degree-lex.
    rules={(1,0):{(0,1):1/p},(2,0):{(0,2):p/a**2},
           (2,1):{(1,2):1/r,(3,3):a*G/r},
           (0,3):{(3,0):a**-3},(1,3):{(3,1):p/(a*r)},
           (2,3):{(3,2):a*r/p}}
    order={3:0,0:1,1:2,2:3}
    for lhs,rhs in rules.items():
        assert all(tuple(order[i] for i in word)<tuple(order[i] for i in lhs) for word in rhs)
    normal,at=normalizer(rules)
    overlaps=[word for word in itertools.product(range(4),repeat=3)
              if word[:2] in rules and word[1:] in rules]
    assert len(overlaps)==4
    for word in overlaps:
        difference=add(at(word,0),scale(at(word,1),-1))
        assert all(red(value)==0 for value in difference.values())
    pairs=list(itertools.product(range(4),repeat=2))
    rels=[add({lhs:1},scale(rhs,-1)) for lhs,rhs in rules.items()]
    relmat=s.Matrix(16,6,lambda row,col:rels[col].get(pairs[row],0))
    pivots=[pairs.index(lhs) for lhs in rules]
    assert relmat[pivots,:]==s.eye(6)
    F=s.Matrix(16,16,lambda row,col:w.get(pairs[row]+pairs[col],0))
    assert all(red(value)==0 for value in F-relmat*F[pivots,:])
    for word in triples:
        assert red(w.get((3,)+word,0)-f.get(word,0))==0
    # All non-polynomial-growth, relation-rank-three Hilbert series in
    # Iyudu--Shkarin Theorems1.6,1.7 fall into these three forms.
    z=s.symbols('z')
    denominators=[1-2*z,1-z-z**3-2*z**4,1-2*z+z*z-z**3-z**4]
    numerators=[1+z,(1+z)*(1+z*z)*(1+z+z*z),sum(z**j for j in range(5))]
    endpoint=[s.factor(d.subs(z,s.Rational(2,3))) for d in denominators]
    assert endpoint==[-s.Rational(1,3),-s.Rational(29,81),-s.Rational(31,81)]
    assert all(d.subs(z,0)==1 for d in denominators)
    assert all(all(coefficient>0 for coefficient in s.Poly(n,z).all_coeffs()) for n in numerators)
    # Tensor covariance under arbitrary diagonal changes checks the c^2,
    # rather than c or c^-2, in the extra-vector orbit formula.
    u,v,h,c=s.symbols('u v h c', nonzero=True)
    factors=(u,v,h,c)
    transformed={word:s.prod(factors[i] for i in word)*value for word,value in w.items()}
    for word,value in w.items():
        expected=c*u*v*h*value if word.count(3)==1 else c**3*u*value
        assert s.expand(transformed[word]-expected)==0
    result={'status':'PASS','scope':'semisimple triple eighth-root normal extension',
            'literature_inputs':['Iyudu-Shkarin arXiv:1806.06829v1 Theorems1.6,1.7',
                                 'Le Bruyn-Smith-Van den Bergh1996 Theorem2.6,Corollary2.7'],
            'exceptional_hilbert_denominators':[str(d) for d in denominators],
            'denominators_at_two_thirds':[str(v) for v in endpoint],
            'quantum_example':'p,r nonzero; q=a²/p; g=Gx; all G including0; a4=-1',
            'overlaps':[''.join('xyzt'[i] for i in word) for word in overlaps],
            'denominators':'monomials in a,p,r only; every fourth root of -1 retained',
            'relations':'six independent graph relations; all flattening columns reduce to zero',
            'syzygy_lift':'left t contraction projects exactly to f',
            'isomorphism_formula':'P^tensor3 f=lambda fprime and c² P g=lambda gprime',
            'limitations':'Full regularity uses cited classification and extension theorems; independent audit pending.'}
    out=Path(__file__).resolve().parents[1]/'certificates/triple31_eighth_extension_certificate.json'
    out.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: cubic growth alternatives and curved quantum extension identities')


if __name__=='__main__':
    main()
