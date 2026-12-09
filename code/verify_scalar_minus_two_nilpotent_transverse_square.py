"""Dual relations and the twelve PBW ambiguities of the nilpotent transverse chart."""
from itertools import product
import sympy as sp

from verify_scalar_minus_three_reducible_klein import normal_form


def main():
    X,Y,V,F = range(4)
    a,b,c,g = sp.symbols("a b c gamma")
    rules = {(X,X):{},(Y,Y):{},(V,V):{(X,Y):g,(Y,X):-g},(F,F):{(X,Y):b,(Y,X):b},
             (V,X):{(X,V):sp.I},(V,Y):{(Y,V):-sp.I},(F,X):{(X,F):1},(F,Y):{(Y,F):1}}
    words = [w for w in product(range(4),repeat=3) if w[:2] in rules and w[1:] in rules]
    assert len(words)==12
    assert all(normal_form(w,rules,0)==normal_form(w,rules,-1) for w in words)
    def q(i,j):
        return sp.eye(16)[:,4*i+j]
    rr=[q(*leading)-sum((v*q(*w) for w,v in rhs.items()),sp.zeros(16,1)) for leading,rhs in rules.items()]
    cover=sp.Matrix.hstack(*rr).T
    dual=[q(V,F),q(F,V),q(X,Y)+g*q(V,V)+b*q(F,F),q(Y,X)-g*q(V,V)+b*q(F,F),
          q(X,V)+sp.I*q(V,X),q(Y,V)-sp.I*q(V,Y),q(X,F)+q(F,X),q(Y,F)+q(F,Y)]
    du=sp.Matrix.hstack(*dual)
    assert cover.rank()==du.rank()==8 and (cover*du).is_zero_matrix
    true=cover[2:,:].copy()
    true[1,:]-=a*q(X,X).T+c*q(Y,Y).T
    full=du.row_join(q(X,X)+a*q(F,F)).row_join(q(Y,Y)+c*q(F,F))
    assert true.rank()==6 and full.rank()==10 and (true*full).is_zero_matrix
    print("PASS every nilpotent transverse square PBW overlap, eight dual relations and two exact normal parameters")


if __name__=="__main__":
    main()
