"""The two complete necessary coefficient charts over the smooth Klein conic."""
from itertools import combinations, combinations_with_replacement

import sympy as sp


PAIRS = list(combinations(range(4),2))


def main():
    labels = ("p","q","u","v","w")
    gram = sp.zeros(5)
    for i,j in combinations_with_replacement(range(5),2):
        gram[i,j] = gram[j,i] = sp.Symbol(labels[i]+labels[j])
    p,q,u,v,w = sp.eye(5).columnspace()
    o = sp.zeros(5,1)
    sources = [
        [[-p,o,-q,o],[o,u,v,p],[-q,v,w,o],[o,p,o,q]],
        [[o,p,o,q],[p,u,u,v],[o,u,u-q,v],[q,v,v,w]],
    ]
    eye = sp.eye(6)
    plane = sp.Matrix.hstack(eye[:,1],eye[:,4],eye[:,2]+eye[:,3])
    reduced = [0,2,5]
    dd = lambda x,y: (x.T*gram*y)[0]
    constraints = [
        (dd(p,v),dd(q,v),dd(q,u)-dd(p,p),dd(p,w)+dd(q,q),dd(p,q)+dd(u,w)-dd(v,v)),
        (dd(p,q)-dd(p,u),dd(q,q)-dd(q,u),dd(q,q)-dd(p,v),dd(p,w)-dd(q,v),dd(u,w)-dd(v,v)),
    ]
    for case,(eta,relations) in enumerate(zip(sources,constraints)):
        def entry(i,j,k,l):
            return dd(eta[i][k],eta[j][l])-dd(eta[i][l],eta[j][k])
        curvature = sp.Matrix([[entry(i,j,k,l) for k,l in PAIRS] for i,j in PAIRS])
        variables = sorted(gram.free_symbols,key=str)
        native = sp.linear_eq_to_matrix(list(curvature*plane),variables)[0]
        given = sp.linear_eq_to_matrix(relations,variables)[0]
        assert native.rank()==given.rank()==native.col_join(given).rank()==5
        substitutions = dict(zip(variables,list(sp.linsolve(relations,variables))[0]))
        residual = curvature.extract(reduced,reduced).subs(substitutions)
        if case==0:
            key = [-dd(p,u),-dd(p,p),-dd(p,q),-dd(q,q),dd(q,w)]
        else:
            key = [-dd(p,p),-dd(p,q),-dd(q,q),-dd(q,v),-dd(q,w)]
        assert residual==sp.Matrix(3,3,lambda i,j:key[i+j]).subs(substitutions)
        # Products of two oriented triple volumes are their mixed Gram determinant.
        def triple_product(y,z):
            return sp.Matrix([[dd(i,j) for j in (p,q,z)] for i in (p,q,y)]).det()
        discriminant = (triple_product(u,w)-triple_product(v,v)).subs(substitutions)
        assert sp.expand(discriminant-residual.det())==0
    print("PASS smooth Klein conic: both five-vector charts, all linear Gram constraints and binary discriminants")


if __name__=="__main__":
    main()
