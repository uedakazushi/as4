"""All dependent L_t charts away from the three Smith roots."""
from itertools import product
import json
from pathlib import Path
import sympy as sp
from verify_double_jordan22 import candidates
from verify_fe_repeated_isomorphism import projector
from verify_qv import rules as qv_rules
from verify_k_clifford22 import rules as k_rules
from verify_clifford_ore_repeated import modular_pivots
from verify_x_full22 import exact_hilbert,exact_hilbert_from_coefficients


def main():
    root = Path(__file__).resolve().parents[1]
    a,u,w,F,M,_ = candidates(0,0)
    t,q,r,h = sp.symbols('t q r h')
    b = sp.symbols('b:16')
    I = sp.I
    source = json.loads((root/'certificates/semisimple22_reduction_certificate.json').read_text())
    chart = next(c for c in source['all_sixteen_B_coefficients_retained'] if c['name']=='L_line')
    L = sp.sympify(chart['rank_one_residual'],locals={'Matrix':sp.Matrix,'I':I,'t':t,**{str(v):v for v in b}})
    g = [0,0,0,1,0,q,q*q,0]
    A = [0,0,1,0,0,0,0,0]+[0]*8
    B = [0]*8+[0,0,1,0,0,0,0,0]
    C,D = g+[0]*8,[0]*8+g
    base_reports = []
    for name,coefficients,sub,modulus in [
        ('A',A,{q:-I/t},None),('B',B,{q:-I*t*t},None),
        ('C',C,{t:I/q**2},None),('D',D,{},q*q-I*t*t)]:
        residual = L.subs(dict(zip(b,coefficients)))
        difference = (residual-sp.Matrix([0,1,q,0])*residual[1,:]).subs(sub)
        if modulus is not None:difference = difference.applyfunc(lambda v:sp.rem(v,modulus,q))
        assert difference.applyfunc(sp.cancel) == sp.zeros(4,6)
        base_reports.append({'support':name,'B':list(map(str,coefficients)),'condition':str(sub) if sub else str(modulus)})
    equations = [q+I/t,q+I*t*t,q*q-I/t,q*q-I*t*t]
    expected = {(0,1):I*(t**3-1)/t,(0,2):-I*(t-I)/t**2,
                (0,3):-I*(t**4-I)/t**2,(1,2):-(t**5+I)/t,
                (1,3):-t*t*(t*t+I),(2,3):-(t**3-1)**2/t**2}
    for (left,right),value in expected.items():
        assert sp.cancel(sp.resultant(equations[left],equations[right],q)-value)==0
    def values(tv,coefficients):
        result = dict.fromkeys(u,0)
        result.update({u[2]:1,u[4]:tv,u[8]:tv*tv})
        result.update(dict(zip(u[16:],coefficients)))
        return result
    # The complete A/B support has an actual two-cycle for every amplitude.
    mc = M.subs(values(t,[r*x+h*y for x,y in zip(A,B)]))
    assert mc[5,:] == a**3*sp.Matrix([[0,0,0,0,r,h,0,0]])
    assert mc[6,:] == a*a*sp.Matrix([[r,0,h,0,0,0,0,0]])
    assert M.subs(values(t,C))[:,2] == sp.Matrix([-a**3,0,0,0,0,0,0,0])
    # At primitive cube roots, a genuine basis shear removes the C amplitude.
    wc = w.subs(values(t,[r*x+h*y for x,y in zip(C,D)]))
    target = w.subs(values(t,[h*x for x in D]))
    P = sp.eye(4)
    P[0,1] = -r/h
    difference = sp.kronecker_product(P,P,P,P)*wc-target
    assert all(sp.rem(sp.cancel(v).as_numer_denom()[0],t*t+t+1,t)==0 for v in difference)
    # At t=1, the two nonzero amplitudes give exactly the K presentation.
    for epsilon in (1,-1):
        R = F.subs(values(1,[x+y for x,y in zip(C,D)])).subs(q,epsilon*a)
        assert (projector(k_rules(a,epsilon))*R).applyfunc(lambda v:sp.rem(v,a**4+1,a)) == sp.zeros(16)
    # B/C has no zero-amplitude target; the nonzero amplitudes normalize to one.
    bc = [x+y for x,y in zip(B,C)]
    R = F.subs(values(-a*a,bc)).subs(q,a*a)
    dimensions,record = exact_hilbert(R,a,5)
    assert dimensions == [1,4,10,20,35,62]
    bc_reports = [{'case':'t=-i','dimensions':dimensions,'ranks':record}]
    x = sp.symbols('x')
    polynomial = sp.cyclotomic_poly(40,x)
    K = sp.QQ.algebraic_field(sp.CRootOf(polynomial,0))
    R = F.subs(values(x**6,bc)).subs({a:x**5,q:x*x})
    def convert(value):
        return K([K.dom.convert(c) for c in sp.Poly(value,x,domain=sp.QQ).all_coeffs()])
    relations = [[(i,j,convert(R[4*i+j,ell])) for i,j in product(range(4),repeat=2) if R[4*i+j,ell]!=0]
                 for ell in range(16)]
    dimensions,record = exact_hilbert_from_coefficients(relations,K,4)
    assert dimensions == [1,4,10,20,37]
    bc_reports.append({'case':'primitive twentieth roots','field_polynomial':str(polynomial),
                       'a':'x^5','t':'x^6','q':'x^2','dimensions':dimensions,'ranks':record,
                       'coverage':'All sixteen pairs (a,t) satisfying a^4=-1,t^5=-a^2 and t primitive of order 20 are Galois conjugate.'})
    # A/D gives all repeated-spectrum Q and V points through explicit maps.
    q_ad = -t**3
    coefficients = [0,0,q_ad,0,0,0,0,0]+[0,0,0,1,0,q_ad,q_ad*q_ad,0]
    maps = [
        ('Q',-t*t,-t,sp.Matrix([[0,0,1,0],[0,t*(t**4-1)/2,0,0],[t**4,0,0,-t],[-1,0,0,t**5]])),
        ('V',t*t,-t**5,sp.Matrix([[0,t**5*(1-t**4),0,0],[0,-t**5*(1-t**4)/2,t**4,0],[t**4,0,0,-t**5],[-1,0,0,-t]]))]
    ad_reports = []
    for family,aa,parameter,P in maps:
        R = F.subs(values(t,coefficients)).subs(a,aa)
        reduce = lambda value:sp.rem(sp.expand(value),t**8+1,t)
        image = projector(qv_rules(family,parameter))*sp.kronecker_product(P,P)*R
        assert image.applyfunc(reduce) == sp.zeros(16)
        determinant = reduce(P.det())
        assert sp.invert(determinant,t**8+1,t) is not None
        assert reduce(parameter**8+1)==0
        reduced = R.applyfunc(reduce)
        sample = reduced.subs(t,3)
        rows = modular_pivots(sample.T)
        columns = modular_pivots(sample[rows,:])
        assert len(rows)==len(columns)==6
        minor = reduce(reduced[rows,columns].det())
        assert sp.invert(minor,t**8+1,t) is not None
        ad_reports.append({'family':family,'a':str(aa),'parameter':str(parameter),'matrix':str(P),
                           'determinant':str(determinant),'rank_six_minor':str(minor),'rows':rows,'columns':columns})
    # Complete the pure-Q patches: only diagonal Q can remain in addition
    # to SZ+qZS when the Smith map is injective.
    qs = sp.symbols('q:4')
    preceding = json.loads((root/'certificates/l_generic22_certificate.json').read_text())
    cq = sp.sympify(preceding['constraint_matrix'],locals={'Matrix':sp.Matrix,'I':I,'t':t,**{str(v):v for v in qs}})
    jordan = cq.subs(dict(zip(qs,[1,1,-1,0])))
    assert sp.cancel(jordan[:6,:].det()+I*(t-I)**2*(t*t+I)**2/t)==0
    monomial_minors = []
    for Qvalues in ([0,1,0,0],[0,0,1,0]):
        determinant = sp.factor(cq.subs(dict(zip(qs,Qvalues)))[:6,:].det())
        numerator,denominator = sp.cancel(determinant).as_numer_denom()
        assert len(sp.Poly(numerator,t).terms())==1 and len(sp.Poly(denominator,t).terms())==1
        monomial_minors.append(str(determinant))
    diagonal = sp.Matrix([1,0,0,1])
    cube = [0,1,-1,0,1,0,0,1]
    minus_coefficients = cube+[0]*8
    assert (L.subs(dict(zip(b,minus_coefficients))).subs(t,-I)-diagonal*sp.Matrix([[0,1,0,0,1,0]])).applyfunc(sp.expand)==sp.zeros(4,6)
    assert M.subs(values(-I,minus_coefficients))[:,2]==sp.Matrix([-a**3,0,0,0,0,0,0,0])
    plus_coefficients = [0]*8+cube
    assert (L.subs(dict(zip(b,plus_coefficients)))-diagonal*sp.Matrix([[0,0,1,0,0,1]])).applyfunc(lambda v:sp.rem(v,t*t-I,t))==sp.zeros(4,6)
    j_maps = []
    for sign in (1,-1):
        aa = sign*t
        aj,qj = -aa,1/t
        terms = [{(0,1):aj,(3,3):-1},{(1,0):aj,(3,3):1},
                 {(2,3):1,(3,2):qj},{(0,2):aj,(2,1):-1},
                 {(1,2):aj,(2,0):-1},
                 {(0,3):qj,(1,3):-qj,(3,0):aj,(3,1):-aj}]
        RJ = sp.Matrix(16,6,lambda i,j:terms[j].get(divmod(i,4),0))
        rc = {(0,1):{(1,0):-t},(2,2):{(3,3):-1},
              (0,0):{(2,3):-aa**3,(3,2):aa**3},
              (2,0):{(0,2):aa*t},(1,2):{(2,1):aa},(1,3):{(3,1):-aa}}
        P = sp.Matrix([[0,0,0,1],[0,0,1,0],[1,-1,0,0],[t*t,t*t,0,0]])
        def reduce4(value):
            numerator,denominator = sp.cancel(value).as_numer_denom()
            return sp.rem(numerator*sp.invert(denominator,t**4+1,t),t**4+1,t)
        assert (projector(rc)*sp.kronecker_product(P,P)*RJ).applyfunc(reduce4)==sp.zeros(16,6)
        assert sp.invert(reduce4(P.det()),t**4+1,t) is not None
        R = F.subs(values(t,plus_coefficients)).subs(a,aa)
        assert (projector(rc)*R).applyfunc(reduce4)==sp.zeros(16)
        mc = M.subs(values(t,plus_coefficients)).subs(a,aa)
        assert reduce4(mc[[0,1,4],[2,0,3]].det())==t
        j_maps.append({'a':str(aa),'J_a':str(aj),'J_q':str(-t**3),'J_kappa':-1,'J_to_chart_matrix':str(P)})
    diagonal_report = {'monomial_Q_minors':monomial_minors,
                       'necessary_parameters':'(t^2+1)(t^4+1)=0; after deleting Smith roots, t=-i or t^2=i.',
                       'minus_i_B':list(map(str,minus_coefficients)),'minus_i_exclusion':'X^2 relation',
                       't_squared_i_B':list(map(str,plus_coefficients)),'J_identifications':j_maps}
    report = {'status':'PASS','scope':'Every L_line chart with t(t-i)(t^2+i) nonzero is F, Q, V, J or K; every pure relation patch is covered.',
              'four_supports':base_reports,'pairwise_resultants':{str(k):str(v) for k,v in expected.items()},
              'AB':'Actual SH and HS relations, H=rX+hY; all amplitudes excluded.',
              'C':'Actual YS column is -a^3 X^2.',
              'D':'Existing F identification from L-GENERIC22, valid for all t nonzero.',
              'CD':'Primitive cube roots shear to D; at t=1 both nonzero amplitudes give K, axes are D or square.',
              'BC_exclusions':bc_reports,'AD_QV_identifications':ad_reports,'diagonal_Q':diagonal_report,
              'remaining':'The three Smith roots, primitive-cube extra line, rank (3,3), independent audit and global coverage.'}
    (root/'certificates/l_line_nondegenerate22_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all nondegenerate L_line charts, exact Q/V/J maps, K collision and complete exclusions')


if __name__=='__main__':
    main()
