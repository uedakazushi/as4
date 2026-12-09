"""Exclude the four remaining L_full values, retaining every kernel term."""
from itertools import combinations
import json
from pathlib import Path
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_double_jordan22 import candidates
from verify_x_full22 import exact_hilbert


def exact_linear_kernel(N,t,x,root,i_power,t_power,q_power,q_sign,c):
    """All B,Z solutions of N B = Q Z; arithmetic in an explicit number field."""
    K = sp.QQ.algebraic_field(root)
    generator = K.unit
    ii,tt,qq = generator**i_power,generator**t_power,q_sign*generator**q_power
    def convert(value):
        polynomial = sp.Poly(value,t,x,domain=sp.QQ_I)
        result = K.zero
        for (pt,px),coefficient in polynomial.terms():
            real,imaginary = sp.expand(coefficient).as_real_imag()
            result += (K.convert(real)+K.convert(imaginary)*ii)*tt**pt*qq**px
        return result
    def expression(value):
        coefficients = value.to_list()
        return sp.expand(sum(sp.Rational(v.numerator,v.denominator)*x**(len(coefficients)-1-j)
                             for j,v in enumerate(coefficients)))
    Q = sp.Matrix([0,1,x,c])
    augmented = N.row_join(-sp.kronecker_product(Q,sp.eye(6)))
    matrix = DomainMatrix([[convert(v) for v in row] for row in augmented.tolist()],augmented.shape,K)
    echelon,pivots = matrix.rref(method='GJ')
    free = [j for j in range(22) if j not in pivots]
    vectors = []
    for column in free:
        vector = [K.zero]*22
        vector[column] = K.one
        for row,pivot in enumerate(pivots):
            vector[pivot] = -echelon[row,column].element
        vectors.append(vector)
    kernel = DomainMatrix(vectors,(len(vectors),22),K).transpose()
    assert (matrix*kernel).is_zero_matrix
    return {'minimal_polynomial':str(K.ext.minpoly.as_expr()),'i_power':i_power,'t_power':t_power,
            'q_power':q_power,'q_sign':q_sign,'q3':c,'free_columns':free,
            'B_and_Z_basis':[[str(expression(v)) for v in vector] for vector in vectors]},vectors


def main():
    root = Path(__file__).resolve().parents[1]
    b,t,q,z = sp.symbols('b:16'),sp.symbols('t'),sp.symbols('q:4'),sp.symbols('z:6')
    x,h = sp.symbols('x h')
    I = sp.I
    source = json.loads((root/'certificates/semisimple22_reduction_certificate.json').read_text())
    chart = next(c for c in source['all_sixteen_B_coefficients_retained'] if c['name'] == 'L_full')
    L = sp.sympify(chart['rank_one_residual'],locals={'Matrix':sp.Matrix,'I':I,'t':t,**{str(v):v for v in b}})
    N = sp.Matrix(list(L)).jacobian(b)
    prior = json.loads((root/'certificates/l_full_generic22_certificate.json').read_text())
    C = sp.sympify(prior['constraint_matrix'],locals={'Matrix':sp.Matrix,'I':I,'t':t,**{str(v):v for v in q}})
    domain = sp.QQ_I.frac_field(*q,*z,h)
    def red_t(value):
        numerator,denominator = sp.cancel(value).as_numer_denom()
        return sp.rem(numerator*sp.invert(denominator,t*t+I,t,domain=domain),t*t+I,t,domain=domain)
    extra = sp.Matrix([[-q[1]*t-q[1]+q[2]*t-I*q[2],0,0,-q[3]*(t-I),0,0]])
    coefficient_row = sp.Matrix([[sp.expand((extra*sp.Matrix(z))[0]).coeff(qi).coeff(zj) for qi in q for zj in z]])
    assert (coefficient_row*N).applyfunc(red_t) == sp.zeros(1,16)
    c9 = C.col_join(extra).applyfunc(red_t).subs({q[0]:0,q[1]:1,q[2]:-1})
    minors = [sp.cancel(red_t(c9[list(rows),:].det())).as_numer_denom()[0]
              for rows in combinations(range(9),6)]
    gb = sp.groebner(minors+[t*t+I],q[3],t,domain=sp.QQ_I,order='lex')
    assert gb.reduce(q[3])[1] == 0
    kernel_B = [0,0,0,1,0,-I*t,I,0]+[0,0,0,0,0,0,0,1]
    assert (N*sp.Matrix(kernel_B)).applyfunc(red_t) == sp.zeros(24,1)
    base_A = [0,0,0,0,0,1,0,0]+[0]*8
    base_B = [0,I*(t-I),-I*t*t-t+I,0,t*(t-I),0,0,0]+[0,0,0,0,0,t**4-I*t**3-t*t+I*t+1,0,0]
    base_C = [0,1,x,0,x*x,0,0,0]+[0]*8
    for scalar,base in [(I*t,base_A),(-1,base_B)]:
        residual = L.subs(dict(zip(b,base)))
        Q = sp.Matrix([0,1,scalar,0])
        assert (residual-Q*residual[1,:]).applyfunc(red_t) == sp.zeros(4,6)
    residual = L.subs(dict(zip(b,base_C))).subs(t,I*x*x)
    assert (residual-sp.Matrix([0,1,x,0])*residual[1,:]).applyfunc(lambda v:sp.rem(v,x**4-I,x)) == sp.zeros(4,6)
    for base in (base_A,base_B):
        residual = L.subs(dict(zip(b,base)))
        Q = sp.Matrix([0,1,I*t,0])
        assert (residual-Q*residual[1,:]).applyfunc(lambda v:sp.rem(v,t*t+t+1,t)) == sp.zeros(4,6)
    assert sp.gcd(sp.Poly(base_B[13],t,domain=sp.QQ_I),sp.Poly(t*t+t+1,t,domain=sp.QQ_I)).degree() == 0
    zeta8 = sp.sqrt(2)*(1+I)/2
    zeta12 = sp.sqrt(3)/2+I/2
    zeta16 = sp.sqrt(2+sp.sqrt(2))/2+I*sp.sqrt(2-sp.sqrt(2))/2
    zeta24 = (sp.sqrt(6)+sp.sqrt(2))/4+I*(sp.sqrt(6)-sp.sqrt(2))/4
    linear_reports = []
    # These Galois orbits cover both roots t^2=-i and both C roots.
    for label,field,ip,tp,qp,sign in [('drop_A',zeta8,2,3,1,-1),
                                     ('drop_B',zeta8,2,3,0,-1),
                                     ('drop_C',zeta16,4,6,1,1)]:
        report,vectors = exact_linear_kernel(N,t,x,field,ip,tp,qp,sign,0)
        assert len(vectors) == 2
        report['case'] = label
        linear_reports.append(report)
    # Primitive cube roots: q3 is zero or normalized to one.
    for label,field,ip,tp,qp,sign in [('cube_A',zeta12,3,4,1,-1),('cube_C',zeta24,6,8,1,1)]:
        for c in (0,1):
            report,vectors = exact_linear_kernel(N,t,x,field,ip,tp,qp,sign,c)
            assert len(vectors) == (2 if label == 'cube_A' and c == 0 else 1)
            if label == 'cube_C' or c == 1:
                assert all(all(not value for value in vector[8:16]) for vector in vectors)
            report['case'] = label
            linear_reports.append(report)
    a,u,w,F,M,_ = candidates(0,0)
    def relation_matrix(tv,coefficients,replacement=None):
        values = dict.fromkeys(u,0)
        values.update({u[0]:1,u[3]:1,u[5]:tv,u[9]:tv*tv})
        values.update(dict(zip(u[16:],coefficients)))
        result = F.subs(values)
        return result if replacement is None else result.subs(replacement)
    hilbert_reports = []
    for sign in (1,-1):
        tv = sign*a**3
        substitutions = {t:tv,I:a*a}
        kb = [sp.sympify(value).subs(substitutions,simultaneous=True) for value in kernel_B]
        bb = [sp.sympify(value).subs(substitutions,simultaneous=True) for value in base_B]
        for label,coefficients,degree,parameters,expected in [
            ('drop_A',[v+h*k for v,k in zip(base_A,kb)],3,(h,),[1,4,10,22]),
            ('drop_B',[v+k for v,k in zip(bb,kb)],4,(),[1,4,10,20,37])]:
            R = relation_matrix(tv,coefficients)
            dims,ranks = exact_hilbert(R,a,degree,parameters)
            assert dims == expected
            hilbert_reports.append({'case':label,'t_sign':sign,'dimensions':dims,'ranks':ranks})
    # For C, x^4=i, t=x^6 and the original a is independently +/-x^2.
    coefficients = [0,1,x,1,x*x,x*x,x**4,0]+[0,0,0,0,0,0,0,1]
    for sign in (1,-1):
        R = relation_matrix(x**6,coefficients,{a:sign*x*x})
        dims,ranks = exact_hilbert(R,x,3,algebraic_root=zeta16)
        assert dims == [1,4,10,21]
        hilbert_reports.append({'case':'drop_C','a_over_x_squared':sign,'dimensions':dims,'ranks':ranks})
    # The sole non-square primitive-cube case has both amplitudes nonzero.
    tv = x**8
    coefficients = [sp.sympify(v).subs({t:tv,I:x**6},simultaneous=True)+c for v,c in zip(base_B,base_A)]
    R = relation_matrix(tv,coefficients,{a:x**3})
    dims,ranks = exact_hilbert(R,x,4,algebraic_root=zeta24)
    assert dims == [1,4,10,20,37]
    hilbert_reports.append({'case':'cube_A_both_amplitudes','dimensions':dims,'ranks':ranks})
    report = {'status':'PASS','scope':'All remaining independent L_t charts excluded. Together with previous results, L_full is empty for every t.',
              'rank_drop_extra_constraint':str(extra),'q_minus_one_groebner':list(map(str,gb)),
              'retained_kernel':list(map(str,kernel_B)),'all_linear_solutions':linear_reports,
              'Hilbert_obstructions':hilbert_reports,
              'specialization':'The symbolic drop_A calculation uses every relation column and polynomial h, giving dim A3>=22 for every h.',
              'normalization':'Nonzero base and kernel amplitudes in B/C have independent diagonal weights; zero cases are square or the prior quartic branch.',
              'remaining':'Dependent and resonant L_t charts, rank (3,3), independent audit and global coverage.'}
    (root/'certificates/l_full_final22_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: every independent L_t chart excluded, including all four last parameter values and kernel coefficients')


if __name__ == '__main__':
    main()
