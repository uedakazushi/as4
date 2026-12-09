"""Complete L_full exclusion outside seven nonzero parameter values."""
import json
from pathlib import Path
import sympy as sp
from verify_double_jordan22 import candidates


def main():
    root = Path(__file__).resolve().parents[1]
    b,t,q,z = sp.symbols('b:16'),sp.symbols('t'),sp.symbols('q:4'),sp.symbols('z:6')
    source = json.loads((root/'certificates/semisimple22_reduction_certificate.json').read_text())
    chart = next(c for c in source['all_sixteen_B_coefficients_retained'] if c['name'] == 'L_full')
    L = sp.sympify(chart['rank_one_residual'],locals={'Matrix':sp.Matrix,'I':sp.I,'t':t,**{str(v):v for v in b}})
    N = sp.Matrix(list(L)).jacobian(b)
    q0,q1,q2,q3 = q
    I = sp.I
    C = sp.Matrix([[0,-q0,0,0,q0,0],
                   [0,q1,0,q0*t*t*(1-I)/2,0,-q0],
                   [0,q2,0,0,-q1,0],
                   [0,0,-q0,-q0*(1+I)/2,q2,0],
                   [(I*t+1)*q0,0,-q1,I*q1*t*t+q1*t-I*q1-I*q2*t-q2,0,q2],
                   [-q0*t*t/(t+I),q3,0,(I*q1+q2)*t*t/(t+I),0,-q1],
                   [-q0/(t+I),0,-q2,(-q1*t+q2)/(t+I),q3,0],
                   [q1*t+I*q2,0,-q3,-I*q3,0,q3]])
    T = sp.Matrix([[sp.expand(f).coeff(qi).coeff(zj) for qi in q for zj in z] for f in C*sp.Matrix(z)])
    assert (T*N).applyfunc(sp.cancel) == sp.zeros(8,16)
    determinant = sp.factor(T[:,[0,1,2,3,6,8,9,10]].det())
    assert sp.cancel(determinant-t**5*(1-I)/(2*(t+I))) == 0
    first = sp.factor(C.subs(q0,1)[[0,1,2,3,4,6],:].det())
    second = sp.factor(C.subs({q0:1,q1:q2})[[0,1,3,4,5,7],:].det())
    assert sp.cancel(first+(1-I)*(q1-q2)**2/(2*(t+I))) == 0
    assert sp.cancel(second-I*(1-I)*(q2*q2-q3)**2*(t-I)**2*(t+I)/2) == 0
    single = sp.factor(C.subs({q0:0,q1:0,q2:1})[[2,3,4,5,6,7],:].det())
    assert sp.cancel(single+I*t*t/(t+I)) == 0
    root_minor = sp.factor(C.subs({q0:0,q1:1})[[1,2,4,5,6,7],:].det())
    root_polynomial = (q2-I*t)*(q2*q2+I*t)*(q2*t*t-I)
    assert sp.cancel(root_minor-I*root_polynomial/(t+I)) == 0
    x = sp.symbols('x')
    B1poly = [0,I*(t-I),-I*t*t-t+I,0,t*(t-I),0,0,0]
    B2poly = [0,0,0,0,0,t**4-I*t**3-t*t+I*t+1,0,0]
    cases = [('A',I*t,{},[0,0,0,0,0,1,0,0]+[0]*8,
              [1,2,4,5,6],[1,2,3,4,5],I*t*(t-1)*(t-I)*(t*t+t+1)/(t+I)),
             ('B',I/t**2,{},B1poly+B2poly,
              [1,2,4,5,7],[0,1,2,3,4],I*(t-1)*(t-I)*(t*t+t+1)/t**2),
             ('C',x,{t:I*x*x},[0,1,x,0,x*x,0,0,0]+[0]*8,
              [1,2,4,5,7],[0,1,2,3,4],-x**5*(x+1)*(x+I)/(x*x+1))]
    a,u,w,F,M,_ = candidates(0,0)
    av = dict.fromkeys(u[:16],0)
    av.update({u[0]:1,u[3]:1,u[5]:t,u[9]:t*t})
    branches = []
    for name,scalar,sub,coefficients,rows,cols,minor in cases:
        cq = C.subs(dict(zip(q,[0,1,scalar,0]))).subs(sub)
        assert sp.cancel(cq[rows,cols].det()-minor) == 0
        residual = L.subs(dict(zip(b,coefficients))).subs(sub)
        Q = sp.Matrix([0,1,scalar,0]).subs(sub)
        assert (residual-Q*residual[1,:]).applyfunc(sp.cancel) == sp.zeros(4,6)
        assert any(sp.cancel(value) != 0 for value in residual)
        if name in ('A','C'):
            mc = M.subs(av).subs(dict(zip(u[16:],coefficients))).subs(sub)
            column = 0 if name == 'A' else 3
            assert mc[:,column] == sp.Matrix([-a**3,0,0,0,0,0,0,0])
        branches.append({'name':name,'q':str(scalar),'substitution':str(sub),
                         'B':list(map(str,coefficients)),'rank_five_rows':rows,'rank_five_columns':cols,'minor':str(sp.factor(minor))})
    # The B branch is exactly the already verified polynomial quartic family.
    prior = json.loads((root/'certificates/l_generic22_certificate.json').read_text())['full_quartic_obstruction']
    assert prior['generic_rank'] == 219
    for actual,expected in zip(B1poly+B2poly,prior['B1']+prior['B2']):
        assert sp.expand(sp.sympify(expected,locals={'a':a,'t':t}).subs(a*a,I)-actual) == 0
    exception = t*(t*t+1)*(t*t+I)*(t**3-1)
    report = {'status':'PASS','scope':'Every L_full target has t in the seven nonzero roots of (t^2+1)(t^2+i)(t^3-1).',
              'constraint_matrix':str(C),'constraint_minor':str(determinant),
              'Q_minors':list(map(str,[first,second,single,root_minor])),
              'branches':branches,'exception_polynomial':str(exception),
              'excluded':'A/C contain X^2; B is the all-specialization quartic dimension >=37 family.',
              'remaining':'The seven nonzero exceptional full-chart values, all exceptional dependent/resonant cases, rank (3,3), global coverage and independent audit.'}
    (root/'certificates/l_full_generic22_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: exhaustive L_full exclusion outside seven nonzero parameter values')


if __name__ == '__main__':
    main()
