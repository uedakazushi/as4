"""Uniform parametric cyclic kernels using only units in a specified localization.

Every Gaussian pivot is a constant times a monomial in the explicitly inverted
parameters. Thus the rank and free-coordinate basis hold at every allowed value.
This routine makes no rank-six or AS-regularity assertion.
"""
from itertools import combinations
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_fixed_projection_kernel import PAIRS,RIGHT,REVLEFT,LEFT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES

def reconstruct_unit_kernel(quadrics,parameters,inverted_parameters):
    parameters=tuple(parameters);inverted_parameters=tuple(inverted_parameters)
    assert all(p.is_real for p in parameters),'Real formal symbols are used only to separate QQ and i*QQ coefficient identities.'
    allowed={parameters.index(p) for p in inverted_parameters}
    frame=s.Matrix.hstack(*[tensor_quad(q) for q in quadrics],*[s.I*q for q in WEDGES])
    tensors=s.Matrix.hstack(*[s.kronecker_product(frame[:,j],frame[:,k])-s.kronecker_product(frame[:,k],frame[:,j]) for j,k in PAIRS])
    constraints=tensors[RIGHT,:]+s.I*tensors;rational=constraints.applyfunc(s.re)
    assert (constraints-rational+s.I*rational[REVLEFT,:]).applyfunc(s.expand)==s.zeros(256,66)
    assert [REVLEFT[REVLEFT[j]] for j in range(256)]==list(range(256))
    field=s.QQ.frac_field(*parameters)
    original=DomainMatrix.from_Matrix(rational).convert_to(field)
    sparse=original.to_sdm();rows=[dict(sparse.get(j,{})) for j in range(256)]
    def allowed_monomial(pp):
        if len(pp)!=1:return False
        return all(not exponent or j in allowed for j,exponent in enumerate(next(iter(pp))))
    def unit(co):return allowed_monomial(co.numer) and allowed_monomial(co.denom)
    pivots=[]
    for rank in range(66):
        candidate=None
        for i in range(rank,256):
            for j,co in rows[i].items():
                if j not in pivots and unit(co):
                    score=len(rows[i])
                    if candidate is None or score<candidate[0]:candidate=(score,i,j,co)
        if candidate is None:break
        _,i,j,co=candidate;assert unit(co)
        rows[rank],rows[i]=rows[i],rows[rank]
        pivotrow={k:v/co for k,v in rows[rank].items()};rows[rank]=pivotrow
        for other in range(rank+1,256):
            if j not in rows[other]:continue
            factor=rows[other][j]
            for k,v in pivotrow.items():
                value=rows[other].get(k,field.zero)-factor*v
                if value:rows[other][k]=value
                elif k in rows[other]:del rows[other][k]
        pivots.append(j)
    assert not any(rows[len(pivots):]),'Nonunit residual pivots require a separate parameter chart.'
    free=[j for j in range(66) if j not in pivots];n=len(free)
    basis=[[field.zero for k in range(n)] for j in range(66)]
    for k,j in enumerate(free):basis[j][k]=field.one
    for row,j in reversed(list(enumerate(pivots))):
        for k in range(n):basis[j][k]=-sum((co*basis[col][k] for col,co in rows[row].items() if col!=j),field.zero)
    matrix=DomainMatrix.from_list(basis,field).to_sparse()
    assert original.matmul(matrix).is_zero_matrix
    assert matrix.extract(free,range(n)).to_Matrix()==s.eye(n)
    assert all(allowed_monomial(co.denom) for row in basis for co in row)
    # Independent left-cycle check, over the typed Gaussian rational-function field.
    complex_field=s.QQ_I.frac_field(*parameters)
    left=DomainMatrix.from_Matrix(tensors+s.I*tensors[LEFT,:]).convert_to(complex_field)
    assert left.matmul(matrix.convert_to(complex_field)).is_zero_matrix
    return {'frame':frame,'tensor_columns':tensors,'kernel':matrix.to_Matrix(),
            'free_rows':free,'uniform_constraint_rank':len(pivots),'parameters':parameters,
            'inverted_parameters':inverted_parameters,'unit_pivot_columns':pivots}
