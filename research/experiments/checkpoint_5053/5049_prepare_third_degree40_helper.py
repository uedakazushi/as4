from pathlib import Path
# Keep the arithmetic and determinant methods from the successful exploration;
# the permanent verifier supplies fixed compression witnesses, never a search.
s=Path('work/5047_third_finite_residue_rank_covers.py').read_text();start=s.index('class Ring:');end=s.index('outpath=',start);classes=s[start:end].replace('prime','self_prime')
# In this module the reduction prime is fixed and explicitly checked at entry.
classes=classes.replace('self_prime','PRIME')
header='''"""Exact norm support and complete positive residue-rank covers on the third component.

Characteristic-zero upper ranks and containments are supplied by the pinned
parent proof. Finite arithmetic below is used only for nonzero resultants.
"""
from pathlib import Path
import json,time,functools,itertools
import sympy as S
from flint import nmod_poly,fmpq_mpoly,fmpq_mpoly_ctx,fmpq_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_third_rational_model import construct_third_model
from first_I_resonant_third_degree2_Koszul import decode,encode
PRIME=65537
CTX=fmpq_mpoly_ctx.get(('u',))

def qqpoly(text):
    d=fmpq_mpoly(text.replace('x','u'),CTX).to_dict()
    return fmpq_poly([d.get((i,),0)for i in range(max((m[0]for m in d),default=0)+1)])

def leafpoly(value):
    d=value.to_dict()
    return fmpq_poly([d.get((i,),0)for i in range(max((m[0]for m in d),default=0)+1)])

def modular(p):
    return nmod_poly([int(c.numerator)*pow(int(c.denominator),-1,PRIME)%PRIME for c in p],PRIME)

def supported(p,D):
    assert p, 'zero polynomial cannot be a unit'
    while p.degree()>0:
        g=p.gcd(D)
        assert g.degree()>0, ('factor outside stated localization',str(p))
        p=p//g

def complete_norm(value):
    n=full_norm(value)
    nr=n.real*n.real+n.imag*n.imag
    nd=n.den*n.den
    g=nr.gcd(nd)
    return leafpoly(nr//g),leafpoly(nd//g)

def determinant(rows,zero):
    n=len(rows)
    assert n and all(len(row)==n for row in rows)
    @functools.cache
    def sub(rr,cc):
        if len(rr)==1:return rows[rr[0]][cc[0]]
        if len(rr)==2:
            i,j=rr;a,b=cc
            return rows[i][a]*rows[j][b]-rows[i][b]*rows[j][a]
        pos=min(range(len(rr)),key=lambda k:sum(bool(rows[rr[k]][j])for j in cc))
        i=rr[pos];rest=rr[:pos]+rr[pos+1:]
        return sum(((-1)**(pos+k)*rows[i][j]*sub(rest,cc[:k]+cc[k+1:])
                    for k,j in enumerate(cc)if rows[i][j]),zero)
    return sub(tuple(range(n)),tuple(range(n)))

def matrix_factory(R,W,points,Q,ref):
    zero=Q.zero
    eye=[[Q(int(i==j))for j in range(4)]for i in range(4)]
    def mul(a,b):
        return [sum((R[4*i+j][k]*a[i]*b[j]for i in range(4)for j in range(4)),zero)for k in range(6)]
    @functools.cache
    def left(j):return [mul(w,points[j])for w in eye]
    def matrix(label):
        if label.startswith('point_left_'):return left(int(label.split('_')[-1]))
        if label.startswith('point_right_'):return [mul(points[int(label.split('_')[-1])],w)for w in eye]
        if label.startswith('distinct_points_'):
            a,b=map(int,label.split('_')[-2:]);return [points[a],points[b]]
        if label.startswith('ideal_'):
            ids=ref['ideal_point_subsets'][label.split('_')[1]]
            return [points[j]for j in ids]if label.endswith('degree1')else[v for j in ids for v in left(j)]
        if label=='source_relation_columns':return R
        if label=='outer_first_flattening':return [[W[64*i+j]for j in range(64)]for i in range(4)]
        if label=='outer_second_flattening':return [[W[16*i+j]for j in range(16)]for i in range(16)]
        if label=='outer_top':return [W]
        raise ValueError(label)
    return matrix

def selected_matrix(matrix,w):
    if 'rows'in w:return [[matrix[i][j]for j in w['columns']]for i in w['rows']]
    assert w['label']=='outer_top'
    return [[matrix[0][w['word']]]]

def factorization_check(p,factors):
    product=fmpq_poly([1])
    for text,e in factors:
        assert isinstance(e,int)and e>0
        product*=qqpoly(text)**e
    assert p==product*(p.leading_coefficient()/product.leading_coefficient())

'''
Path('code/first_I_resonant_third_degree40_open.py').write_text(header+classes+'\n')
