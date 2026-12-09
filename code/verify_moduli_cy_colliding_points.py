"""Exact limits of CY relation spaces at colliding basepoints."""
import sympy as s

import verify_cy_zero_commutators_double_simple_nonzero_complete as ds
from verify_moduli_cy_zero_four_points import chart, setup


def coefficients(record):
    return {s.Symbol(name): s.sympify(value) for name, value in record.items()}


def four_to_three():
    l, x, g, U, K, A, B, *_ = setup()
    xx, gg, U0, K0, A0, _, B0, *_ = ds.setup()
    t, q, p, h, z, v = s.symbols('t q p h z v', nonzero=True)
    H, R, _ = chart(l, x, g, p, h, 1)
    e = s.Symbol('e')
    S = {**dict.fromkeys(x, 0), x[0]: 1, x[2]: 1, x[5]: 1, x[9]: (l+1)*(l-e)/16,
         x[14]: l*(l+1-e)/16, x[20]: e/16}
    a,b,c,d = s.eye(4).columnspace()
    plus, minus = b+t*a, b-t*a
    # The columns are b^2-t^2 a^2, ac, ad, bc, bd, cd.
    moving = U0.copy()
    moving[:,0] -= t**2*s.kronecker_product(a,a)
    left = (U0.T*U0).inv()*U0.T
    wedge = (K0.T*K0).inv()*K0.T
    L = (t+1)/(t-1)
    rows = [
        ('a1_1', R, {}, 8*s.I*t*(1-3*t), -4*s.I, False, None),
        ('c1u', H, {p:1+q**2}, 4*q*(1-2*t), -4*q, False, -1/(4*q)),
        ('c1s', S, {e:16/q**2-(2+32/q**2)*t}, q, -q, False, q**(-2)),
        ('a2', H, {p:1+q*t**2}, -1, -1/(2*t), True, -1/(4*q)),
    ]
    for key, source, pars, w, ratio, bc, target_h in rows:
        P = (s.Matrix.hstack(z*c,plus,w*minus,v*d) if bc
             else s.Matrix.hstack(plus,z*c,v*d,w*minus))
        prod = t*w/(4*(t-1)) if bc else w*(t-1)
        square = s.kronecker_product(P,P)
        sym, alt = left*square*U, wedge*square*K
        assert (square*U-moving*sym).applyfunc(s.cancel).is_zero_matrix
        change = {l:L, **pars}
        def specialize(block):
            vec = block.applyfunc(lambda f:s.cancel(f.subs(change).subs(v,prod/z)
                                                    .subs(z,s.sqrt(prod*ratio))))
            for val in vec:
                assert s.cancel(val).as_numer_denom()[1].subs(t,0) != 0
            return vec.subs(t,0).applyfunc(s.cancel)
        first = specialize(sym*A*sym.T/(z*v*w*(1+l)))
        second = specialize(sym*B.xreplace(source)*alt.T/(z*v*w*(1+l)))
        target = coefficients(ds.NORMAL_DATA[key])
        if target_h is not None:
            target = {xx:vv.subs(s.Symbol('h'),target_h) for xx,vv in target.items()}
        assert first == A0
        assert (second-B0.xreplace(target)).applyfunc(s.cancel).is_zero_matrix
    print("211 L,T,U,V: limits of full symmetric and mixed blocks verified")



def three_to_two():
    import verify_cy_zero_commutators_curvilinear_two_two_complete as tt
    import verify_cy_zero_commutators_curvilinear_three_one_complete as ct

    _, _, U, K, A, _, B, *_ = ds.setup()
    a,b,c,d = s.eye(4).columnspace()
    xy = s.kronecker_product
    t = s.Symbol('t', nonzero=True)
    h = s.Symbol('h')
    for kind, module in [('22',tt), ('31',ct)]:
        _, _, U0,K0,A0,_,B0,*_ = module.setup()
        moving = U0.copy()
        if kind == '22':
            P = s.Matrix.hstack(a/(2*t)-b/2,b,d+t*c,(d-t*c)/(2*t))
            params = coefficients(ds.NORMAL_DATA['a2'])
            params = {x:val.subs(h,-4*t**2) for x,val in params.items()}
            scale = 1/(2*t)
            moving[:,1] -= t**2*xy(c,c)
            expected = B0.xreplace(coefficients(tt.NORMAL_DATA['a1']))
        else:
            k = s.sqrt(-1+t/16)
            p0, p1 = a-c/t**2, b-c/t
            P = s.Matrix.hstack(t*p0+(1-k**2)*p1/(2*k**2), p1,k*c/t,-d/k)
            params = coefficients(ds.NORMAL_DATA['c1s'])
            params = {x:val.subs(h,1/t) for x,val in params.items()}
            scale = 1/t
            ac = (xy(a,c)+xy(c,a))/2
            moving[:,1] -= t*ac
            moving[:,2] -= t**2*ac
            def com(x,y):
                return xy(x,y)-xy(y,x)
            R0 = U0+s.Matrix.hstack(-2*com(a,d),-2*com(b,d),2*com(c,d),
                                    2*com(a,b)-com(a,c)/8,-2*com(a,c)+com(b,c)/8,2*com(b,c))
            expected = ((K0.T*K0).inv()*K0.T*(R0-U0)*A0).T
        rows = list(U0.T.rref()[1]) if kind=='22' else [5,6,10,3,7,11]
        square = xy(P,P)
        S = moving[rows,:].inv()*(square*U)[rows,:]
        E = (K0.T*K0).inv()*K0.T*square*K
        assert (square*U-moving*S).applyfunc(s.cancel).is_zero_matrix
        for mat, target in [(S*A*S.T,A0),(S*B.xreplace(params)*E.T,expected)]:
            actual = (mat/scale).applyfunc(s.cancel)
            assert all(s.denom(v).subs(t,0) != 0 for v in actual)
            assert (actual.subs(t,0)-target).applyfunc(s.cancel).is_zero_matrix
    print('22 and 31: checked specialization of all six ordinary relations')


if __name__ == '__main__':
    four_to_three()
    three_to_two()
