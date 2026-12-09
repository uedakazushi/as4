"""Boundary of the balanced rank-five family at a zero mixed pairing."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_complement_pure import J as alternating
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    a, b, beta, c, d, f, g, gamma, i, k, l, m, o, p, r, t, u,
)
from verify_scalar_minus_zero_rank_five_complement_three_conic_boundary import coefficient_values
from verify_scalar_minus_zero_rank_five_complement_three_fourth import (
    A, D, special_charts, special_matrix,
)
from verify_scalar_minus_zero_rank_five_four_both_balanced_conics import R, eta, general, q, time_squared
from verify_scalar_minus_zero_rank_five_four_both_balanced_surface import coefficients


def verify_fourth_roots():
    target = special_matrix().subs(special_charts()[0], simultaneous=True)
    names = sp.Matrix([[a,b,c,d], [b,g,d,i], [c,d,l,m], [d,i,m,p]])
    for root in (sp.I, -sp.I):
        alpha = -1-D/A
        offset = A/(1-root)
        target_root = target.xreplace({sp.I:root})
        for sign in (1,-1):
            vals = coefficients(root,sign,k,alpha,offset)
            zero = {key:sp.cancel(sp.sympify(value).subs(k,0), extension=sp.I)
                    for key,value in vals.items()}
            assert [zero[x] for x in (f,k,o,r)] == [1,0,1,1]
            assert sp.expand(zero[u]-sign*(1+root)/2) == 0
            assert sp.expand(zero[t]*zero[u]) == 1
            assert zero[beta] == -4*root and zero[gamma] == 0
            error = names.xreplace(zero)-sign*target_root
            assert error.applyfunc(lambda x:sp.cancel(x,extension=sp.I)).is_zero_matrix
            open_factor = (alpha+1)*offset*(1+alpha**2*offset)
            expected = -D*((A+D)**2+(1-root)*A)/(A*(1-root)**2)
            assert sp.cancel(open_factor-expected, extension=sp.I) == 0


def verify_three_entry_collision():
    slope, n, height = sp.symbols("slope n height")
    conic, graph = general()

    def chart(expr):
        regular = sp.cancel(expr).subs({d:n+sp.S.Half, i:height+eta/2},
                                      simultaneous=True).subs(k,0)
        return sp.factor(sp.cancel(regular).subs(q,2+(R**2+1)/slope))

    F = chart(conic/(q-2))
    assert sp.factor(chart((R-1)**2/time_squared-1)-(R**2+1)**2/(2*slope)) == 0
    slope0 = -2*height**2/(height+n**2+sp.Rational(1,4))
    for root in (sp.I,-sp.I):
        special = F.subs(R,root)
        assert sp.expand(special+2*height**2+slope*(height+n**2+sp.Rational(1,4))) == 0
        special_g = chart(graph[g]).subs(R,root)
        assert sp.cancel(special_g+slope*(1+2*root*n+2*height)/(2*(slope-2))) == 0
        for expr in graph.values():
            denominator = chart(expr).as_numer_denom()[1].subs(R,root)
            assert sp.factor(denominator.subs(slope,slope0)) != 0


def verify_two_entries():
    B,G = sp.symbols("B G")
    H = R**2+1
    subst = {b:H*B/(u*(R**2-1)), g:H**2*G/(2*u*(R**2-1))}
    weights = {a:0,b:-1,c:1,d:0,g:-2,i:-1,l:2,m:1,p:0,
               f:0,k:-1,o:1,r:0,t:0,u:0,beta:1,gamma:-1}
    source = coefficient_values(R,u,b,g)
    transformed = {key:sp.factor(H**weights[key]*sp.sympify(val).subs(subst, simultaneous=True))
                   for key,val in source.items()}
    for root in (sp.I,-sp.I):
        special = {}
        for key,expr in transformed.items():
            num,den = expr.as_numer_denom()
            den = sp.expand(den.subs(R,root))
            assert den != 0 and all(x == u for x,_ in sp.factor_list(den,extension=sp.I)[1])
            special[key] = sp.cancel(num.subs(R,root)/den, extension=sp.I)
        assert [special[x] for x in (f,k,o,r)] == [1,0,0,1]
        assert sp.cancel(special[b]+B/(2*u)) == sp.cancel(special[g]+G/(4*u)) == 0
        assert sp.cancel(special[beta]+2*(1+2*root*u**2)/u**2) == 0
        assert sp.cancel(special[gamma]-1/(2*u**2)) == 0


def verify_zero_entries():
    z, slope = sp.symbols("z slope")
    H = R**2+1
    U = (R-1)/z**2
    G = slope/(2*slope-U*(slope**2+1))
    B = (U*slope-1)*G
    subst = {u:1/z**2,b:H*z**2*B/(R**2-1),g:H**2*z**2*G/(2*(R**2-1))}
    weights = {a:0,b:-2,c:2,d:0,g:-4,i:-2,l:4,m:2,p:0,
               f:1,k:-1,o:3,r:1,t:0,u:2,beta:0,gamma:-4}
    source = coefficient_values(R,u,b,g)
    zero = {}
    for key,value in source.items():
        expr = sp.factor(z**weights[key]*sp.sympify(value).subs(subst, simultaneous=True))
        assert sp.factor(expr.as_numer_denom()[1].subs(z,0)) != 0
        zero[key] = sp.factor(expr.subs(z,0))
    assert [zero[x] for x in (f,k,o,r,t,u)] == [0,0,0,0,0,1]
    assert sp.factor(zero[beta]-2*(R-1)**2/H) == sp.factor(zero[gamma]-H/2) == 0
    gram = sp.Matrix([[a,b,c,d], [b,g,d,i], [c,d,l,m], [d,i,m,p]]).xreplace(zero)
    X = (alternating.inv()*gram)[[0,2],[0,2]]
    height = 2*R/((R+1)*(1+slope**(-2)))
    assert sp.factor(X[0,0]-height/slope) == 0 and X.trace().cancel() == 0
    assert sp.factor(X[0,1]*X[1,0]-height**2) == 0

    # R=-1 is reached by sending the free even parameter to infinity.
    a0 = sp.Symbol("a0", nonzero=True)
    rr, h0 = z-1, 2/(a0*z)
    height = 2*rr/((rr+1)*(1+h0**2))
    D = sp.diag(1,-1)
    X = height*sp.Matrix([[-h0,1],[1,h0]])
    Y = rr*(1-rr)*D/(1+rr)+h0*X
    Z = -(1-rr)*D/(1+rr)+h0*X
    swap = sp.Matrix([[0,1],[1,0]])
    for block,expected in [(X,a0*D), (Y,D-a0*swap), (Z,-D-a0*swap)]:
        assert block.applyfunc(lambda e:sp.cancel(e).subs(z,0)) == expected


if __name__ == "__main__":
    verify_fourth_roots()
    verify_three_entry_collision()
    verify_two_entries()
    verify_zero_entries()
    print("PASS: primitive surfaces, three- and two-entry conics, and the even zero-cross boundary")
