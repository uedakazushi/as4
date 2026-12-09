#!/usr/bin/env python3
"""Rational tangent and syzygy ranks for a dominant family of six-dimensional quadric systems."""
from itertools import combinations_with_replacement,product

from flint import fmpq_mat, fmpq_mpoly_ctx
from sympy import sympify

from scalar_quarter_fixed_projection_kernel import Y,reconstruct


R = fmpq_mpoly_ctx.get(('a','b','c','d'))
X = R.gens()
a,b,c,d = X
net = (a*c-b*b,a*d-b*c,b*d-c*c)


def monomials(degree):
    return sorted(tuple(word.count(i) for i in range(4))
                  for word in combinations_with_replacement(range(4),degree))


def coefficients(f,mons):
    d = f.to_dict()
    return [d.get(m,0) for m in mons]


def rank(forms,degree):
    mons = monomials(degree)
    return fmpq_mat([coefficients(f,mons) for f in forms]).rank()


def tangent(part,whole):
    mons = monomials(2)
    matrix = [[0]*30 for _ in range(34)]
    for h,f in enumerate(part):
        for i,j in product(range(4),repeat=2):
            matrix[4*i+j][10*h:10*h+10] = coefficients(f.derivative(i)*X[j],mons)
        for n,q in enumerate(whole):
            matrix[16+6*h+n][10*h:10*h+10] = coefficients(q,mons)
    return fmpq_mat(matrix).rank()-3*len(whole)


def main():
    g = [[1,1,1,0],[0,1,2,3],[2,-1,1,1],[1,2,0,1]]
    assert fmpq_mat(g).det()==20
    substitution = [sum((i*x for i,x in zip(row,X)),R.constant(0)) for row in g]
    other = tuple(f.compose(*substitution) for f in net)
    whole = net+other
    assert rank(whole,2)==6 and tangent(net,whole)==tangent(other,whole)==12
    assert rank([q*x for q in whole for x in X],3)==20
    assert rank([f*q for f,q in product(net,other)],4)==9
    q = [sympify(str(f).replace('^','**'),locals=dict(zip(('a','b','c','d'),Y)))
         for f in whole]
    native = reconstruct(q,bordered=False)
    assert native['constraint_rank']==60 and native['SS_Pfaffian']==0
    print('Two twisted-cubic nets: tangent 24, cubic span 20, mixed products 9, cyclic rank 60, principal Pfaffian zero. PASS')


if __name__=='__main__':
    main()
