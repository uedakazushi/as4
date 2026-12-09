"""The full four-entry, nonzero-self, zero-cross locus is a balanced divisor."""
import sympy as sp
from verify_scalar_minus_zero_rank_five_four_both_balanced_conics import (
    R, a, b, beta, c, d, eta, g, gamma, general, i, k, l, m, p, q,
    time_squared, u,
)
from verify_scalar_minus_zero_rank_five_four_negative_mixed_conic import (
    L, M0, P0, T, U, V, conic, sol, support,
)
from verify_scalar_minus_zero_rank_five_four_negative_mixed_opposite import coefficients
from verify_scalar_minus_zero_rank_five_four_negative_mixed_critical import quadrics

I = sp.I
keys = [a,b,c,d,g,i,l,m,p]


def at(f, var, value):
    num, den = sp.cancel(f).as_numer_denom()
    assert sp.expand(den.subs(var,value)) != 0
    return sp.cancel(num.subs(var,value)/den.subs(var,value))


def from_balanced():
    e, Q, D, N = sp.symbols("e Q D N")
    F, S = general()
    def limit(f, weight):
        scaled = e**weight*f.subs({k:e-1,q:Q/e,d:D/e,i:N/e}, simultaneous=True)
        return at(scaled,e,0).subs({Q:support[beta]*support[u]**2,
                                    D:d*support[u],N:i*support[u]}, simultaneous=True)
    assert sp.cancel(limit(time_squared,-2)-1/support[u]**2) == 0
    assert sp.cancel(limit(eta,1)-support[gamma]*support[u]**2) == 0
    for key in keys:
        assert sp.cancel(limit(S.get(key,key),1)-support[u]*sol.get(key,key)) == 0
    ratio = -16*L**2*(R+1)**2/(R**4*(L**2-1)**3)
    assert sp.cancel(limit(F,2)-ratio*conic) == 0


def opposite():
    e = sp.Symbol("e")
    iv = (m-M0+U*d)/V
    source = [sp.cancel(sol.get(key,key).subs(i,iv)) for key in keys]
    F = sp.cancel(conic.subs(i,iv))
    for eps in (1,-1):
        values = {R:-1+e,L:eps-e/u}
        target = coefficients(eps)
        d0 = eps*(1-m*u)
        limit = lambda f: at(f.subs(values,simultaneous=True),e,0)
        assert sp.cancel(limit(F)+4*(d-d0)/(u-eps)) == 0
        for key,expr in zip(keys,source):
            assert sp.cancel(limit(expr).subs(d,d0)-target[key]) == 0


def projection():
    inv = {d:(p-g)/(2*T), i:(P0-(p+g)/2)/U}
    source = {key:sp.cancel(sol.get(key,key).subs(inv,simultaneous=True)) for key in keys}
    return source, sp.cancel(conic.subs(inv,simultaneous=True))


def primitive(source, F):
    z = sp.Symbol("z")
    pp, gg = (R+R**2*z)/(R+1), (R-R**2/z)/(R+1)
    target = [(gg+R**2-R)/R**2,gg/R-1,(R-1)/R,0,gg,R**2-R,
              (pp+R**2-R)/R**2,1-pp/R,pp]
    inputs = {p:I*pp,g:I*gg}
    eq = at(F/(L**2+1)**2,L,I)
    assert sp.cancel(eq.subs(inputs,simultaneous=True)) == 0
    assert sp.cancel(eq.diff(g).subs(inputs,simultaneous=True)) != 0
    for key, value in zip(keys,target):
        assert sp.cancel(at(source[key],L,I).subs(inputs,simultaneous=True)-I*value) == 0


def critical(source, F):
    alpha = (1+I)/2
    v, aux = sp.symbols("v aux")
    ring = [g,l,m,i,p]
    divisor = p*(p-alpha)*(i-p+2*alpha)
    G = sp.groebner(quadrics,*ring,order="grevlex",extension=I)
    S = sp.groebner([1-aux*divisor,*quadrics],aux,*ring,order="lex",extension=I)
    assert all(G.reduce(f)[1] == 0 for f in S if not f.has(aux))
    # On this open graph g, m and l are recovered successively from i,p.
    generic = {g:alpha+(i+alpha)**2/(p-alpha)}
    generic[m] = sp.solve(quadrics[1],m)[0]
    generic[l] = sp.solve(quadrics[0],l)[0].subs(m,generic[m])
    assert all(sp.cancel(f.subs(generic,simultaneous=True)) == 0 for f in quadrics)

    def lead(poly):
        terms = sp.Poly(poly,R,L)
        for n in range(terms.total_degree()+1):
            value = sum(co*sp.binomial(x,n-j)*sp.binomial(y,j)*I**(x+y-n)*v**(n-j)
                        for (x,y),co in terms.terms() for j in range(n+1)
                        if x >= n-j and y >= j)
            simple = sp.expand(value)
            if simple != 0:
                return n,simple
        raise ValueError("zero polynomial has no leading term")

    def coefficient(expr):
        num, den = sp.cancel(expr).as_numer_denom()
        a,b = lead(num)
        c,h = lead(den)
        return a-c,sp.cancel(b/h)

    # At R=I+v*e, L=I+e all original nine coordinates extend.
    assert all(coefficient(f)[0] >= 0 for f in source.values())
    order, value = coefficient(source[i]/I)
    assert order == 0
    order, equation = coefficient(F)
    assert order == 1
    gp = {g:I*g,p:I*p}
    v0 = -(g+p)/(2*(i+1+I))
    assert sp.cancel(value.subs(gp, simultaneous=True).subs(v,v0)-i) == 0
    residual = equation.subs(gp,simultaneous=True).subs(v,v0)
    ratio = -2*I*(i+1+I)/(g-2*i+p-2-2*I)
    assert sp.cancel(residual-ratio*quadrics[-1]) == 0
    slope = equation.diff(g).subs(gp,simultaneous=True).subs(v,v0)
    assert sp.cancel(slope.subs(generic,simultaneous=True)) != 0


def tangent():
    from verify_scalar_minus_zero_rank_five_four_negative_mixed_regular import (
        finite, native_tensor, off, pairs,
    )
    from verify_scalar_minus_zero_rank_five_four_negative_mixed_conic import (
        A,B,bad_parameter,base_units,q as parameter,
    )
    from verify_moduli_cy_external_components import check_tangent
    point = {R:sp.Integer(2), L:sp.Integer(3), parameter:sp.Integer(5)}
    regular = [*base_units,B-A*parameter**2,parameter-bad_parameter,parameter+bad_parameter]
    assert all(sp.sympify(v).subs(point) != 0 for v in regular)
    values = {**support,**{x:sp.cancel(v.subs(finite,simultaneous=True))
                           for x,v in sol.items()},**finite,R:R}
    values = {x:sp.sympify(v) for x,v in values.items()}
    basis = native_tensor(off,beta,gamma,R,{x:x for x in values})
    columns = sp.Matrix.hstack(*[basis[:,4*j+n]+basis[:,4*n+j] for j,n in pairs])
    specialized = {x:v.subs(point) for x,v in values.items()}
    # Apply the chain rule before expanding in the three moduli coordinates.
    jacobian = columns.reshape(96,1).jacobian(list(values)).subs(specialized)
    jets = columns.subs(specialized)
    for coordinate, value in point.items():
        velocity = sp.Matrix([v.diff(coordinate).subs(point) for v in values.values()])
        jets += (coordinate-value)*(jacobian*velocity).reshape(16,6)
    check_tangent("negative mixed", jets, point, (44,41,15,3,18))


if __name__ == "__main__":
    from_balanced()
    opposite()
    table, quadric = projection()
    primitive(table,quadric)
    critical(table,quadric)
    tangent()
    print("PASS: k=-1 conic, both opposite signs, primitive hyperbolae and critical surface.")
