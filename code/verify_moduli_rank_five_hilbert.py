#!/usr/bin/env python3
"""A singular-Gram boundary in Y which is not AS regular or Koszul.

The exact degree-five quotient has dimension 59, not 56.  The computation
uses both the successive-quotient method in the previous verifier and an
independent full word-relation matrix with 1024 rows and 1536 columns.
The all-degree growth proof and the Schur degeneration are kept in
verify_moduli_rank_five_boundary.py, without a duplicate curve implementation here.
No floating-point test or generic-Koszul-openness claim is used.
"""

import argparse
import json
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from moduli_tangent import relation_matrix
from verify_moduli_singular_schur_candidate import (
    candidate, hilbert_dimensions, quadratic_dual, rank, word_multiples,
)


def primal_relations():
    """The order of letters is v,x,y,z = 0,1,2,3."""
    return relation_matrix([
        {(0,0):1,(1,1):1,(2,2):1,(3,3):1},
        {(0,1):1,(1,0):1,(2,3):-1,(3,2):1},
        {(0,2):1,(2,0):1,(3,1):-1,(1,3):1},
        {(0,3):1,(3,0):1,(1,2):1,(2,1):-1},
        {(1,1):1,(1,3):-1,(3,1):1},
        {(1,2):1,(2,1):1,(2,3):1,(3,2):-1},
    ])


def verify_non_koszul(full_certificate=False):
    M,R0=candidate()
    R=primal_relations()
    assert rank(R)==rank(R.row_join(R0))==6
    dual=quadratic_dual(M,R)
    dims=hilbert_dimensions(R,4,5)
    assert dims=={0:1,1:4,2:10,3:20,4:35,5:59}
    # Independent construction: all u*r_j*w with |u|+|w|=3.
    direct=word_multiples(R,4,5)
    assert direct.shape==(1024,1536)
    direct_rank=rank(direct)
    assert direct_rank==965
    report={
        'field':'Q',
        'actual_quadratic_dual':dual,
        'successive_quotient_dimensions':dims,
        'full_degree_five_relation_matrix_shape':list(direct.shape),
        'full_degree_five_relation_matrix_rank':direct_rank,
        'A5_dimension':59,
        'polynomial_Hilbert_series_requires_A5':56,
        'AS_regular_in_the_target_class':False,
        'Koszul':False,
        'dual_Koszul':False,
    }
    if full_certificate:
        # A reproducible upper-rank witness: 59 independent linear
        # functionals on length-five words annihilate every relation.
        # RREF gives one normal word for each functional; its indicated
        # 59-by-59 coordinate submatrix is the identity.
        dm=DomainMatrix.from_Matrix(direct.T).convert_to(sp.QQ)
        rr,pivots=dm.rref()
        reduced=rr.to_Matrix()
        normal_words=[i for i in range(1024) if i not in pivots]
        Q=sp.zeros(59,1024)
        for j,w in enumerate(normal_words):Q[j,w]=1
        for j,p in enumerate(pivots):
            for a,w in enumerate(normal_words):Q[a,p]=-reduced[j,w]
        assert len(pivots)==965 and len(normal_words)==59
        assert Q[:,normal_words]==sp.eye(59)
        assert Q*direct==sp.zeros(59,1536)
        report['quotient_normal_word_indices']=normal_words
        report['independent_59_functional_witness_checked']=True
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--full-certificate',action='store_true')
    args=parser.parse_args()
    result={'status':'PASS','nonregularity':verify_non_koszul(args.full_certificate)}
    print(json.dumps(result,indent=2,ensure_ascii=False))
