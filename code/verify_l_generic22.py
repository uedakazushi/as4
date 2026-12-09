"""All-parameter Smith strata and the generic dependent L_t chart."""
from itertools import combinations
import json
from pathlib import Path
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import smith_normal_decomp
from verify_double_jordan22 import candidates


def full_quartic_obstruction(a,u,F,t):
    """Use all sixteen relation columns, so specialization cannot lose relations."""
    j = a*a
    B1 = [0,j*(t-j),-j*t*t-t+j,0,t*(t-j),0,0,0]
    B2 = [0,0,0,0,0,t**4-j*t**3-t*t+j*t+1,0,0]
    values = dict.fromkeys(u,0)
    values.update({u[0]:1,u[3]:1,u[5]:t,u[9]:t*t})
    values.update(dict(zip(u[16:],B1+B2)))
    R = F.subs(values)
    K = sp.QQ.algebraic_field(sp.sqrt(2)*(1+sp.I)/2)
    domain = K.frac_field(t)
    coefficients = [[domain.from_sympy(R[word,ell].subs(a,K.ext.as_expr()))
                     for ell in range(16)] for word in range(16)]
    data = {}
    for position in range(3):
        for left in range(4**position):
            for right in range(4**(2-position)):
                for ell in range(16):
                    row = {(left*16+word)*4**(2-position)+right:coefficients[word][ell]
                           for word in range(16) if coefficients[word][ell]}
                    if row:
                        data[(position*16+left*4**(2-position)+right)*16+ell] = row
    matrix = DomainMatrix(data,(768,256),domain)
    echelon,pivots = matrix.rref(method='GJ')
    assert len(pivots) == 219
    free = [column for column in range(256) if column not in pivots]
    free_index = {column:index for index,column in enumerate(free)}
    kernel_data = {column:{index:domain.one} for index,column in enumerate(free)}
    for row_index,row in echelon.to_dod().items():
        entries = {free_index[column]:-value for column,value in row.items()
                   if column in free_index and value}
        if entries:
            kernel_data[pivots[row_index]] = entries
    kernel = DomainMatrix(kernel_data,(256,37),domain)
    assert (matrix*kernel).is_zero_matrix
    return {'B1':list(map(str,B1)),'B2':list(map(str,B2)),
            'quartic_relation_matrix_shape':[768,256],'generic_rank':219,
            'pivot_columns':list(pivots),'all_specializations':'dim A4 >= 37 for every t; all 220-minors vanish identically.',
            'amplitude':'Any nonzero common B amplitude is removed by scaling the V eigenspace.'}


def main():
    root = Path(__file__).resolve().parents[1]
    source = json.loads((root/'certificates/semisimple22_reduction_certificate.json').read_text())
    b,t,q,z = sp.symbols('b:16'),sp.symbols('t'),sp.symbols('q:4'),sp.symbols('z:6')
    smith_reports = []
    maps = {}
    for name in ('L_full','L_line'):
        chart = next(c for c in source['all_sixteen_B_coefficients_retained'] if c['name'] == name)
        L = sp.sympify(chart['rank_one_residual'],locals={'Matrix':sp.Matrix,'I':sp.I,'t':t,**{str(v):v for v in b}})
        linear_map = sp.Matrix(list(L)).jacobian(b)
        domain = sp.QQ_I.poly_ring(t)
        dm = DomainMatrix([[domain.from_sympy(v) for v in row] for row in linear_map.tolist()],linear_map.shape,domain)
        d,left,right = smith_normal_decomp(dm)
        assert d == left*dm*right
        diagonal = [domain.to_sympy(d[j,j].element) for j in range(16)]
        assert diagonal == [sp.Integer(1)]*15+[t**3-sp.I*t*t+sp.I*t+1]
        lm,rm = left.to_Matrix(),right.to_Matrix()
        assert lm.det() in (1,-1) and rm.det() in (1,-1)
        smith_reports.append({'chart':name,'diagonal':list(map(str,diagonal)),
                              'left_unimodular':str(lm),'right_unimodular':str(rm)})
        maps[name] = (L,linear_map)
    L,linear_map = maps['L_line']
    q0,q1,q2,q3 = q
    C = sp.Matrix([[sp.I*q1/t+q2,-sp.I*q0*t,0,0,-sp.I*q0/t,0],
                   [0,0,-q0,sp.I*q1*t*t+q2,0,-q0*t**4],
                   [0,-q1,0,0,q2,0],[0,0,-q1,0,0,q2],
                   [q3,-sp.I*q2*t,0,0,-q1,0],[0,0,-q2,q3,0,sp.I*q1*t*t],
                   [0,-q3,0,0,q3,0],[0,0,-q3,0,0,q3]])
    constraints = sp.Matrix([[sp.expand(f).coeff(qi).coeff(zj) for qi in q for zj in z] for f in C*sp.Matrix(z)])
    assert (constraints*linear_map).applyfunc(sp.expand) == sp.zeros(8,16)
    assert sp.factor(constraints[:,[1,2,7,8,10,11,19,20]].det()) == t**3
    jordan = C.subs(dict(zip(q,[1,1,-1,0])))
    jordan_det = sp.factor(jordan[:6,:].det())
    assert jordan_det == -sp.I*(t-sp.I)**2*(t*t+sp.I)**2/t
    # All four generic supports, with every B coefficient restored.
    x = sp.symbols('x')
    cases = [
        ('A',-sp.I/t,[1,0,0,0,0,0],{},[0,0,-sp.I/t,0,0,0,0,0]+[0]*8),
        ('B',-sp.I*t*t,[0,0,0,1,0,0],{},[0]*8+[0,0,1,0,0,0,0,0]),
        ('C',x,[0,x,0,0,1,0],{t:sp.I/x**2},[0,0,0,1,0,x,x*x,0]+[0]*8),
        ('D',x,[0,0,x,0,0,1],{},[0]*8+[0,0,0,1,0,x,x*x,0])]
    branch_reports = []
    for name,scalar,Z,sub,coefficients in cases:
        difference = L.subs(dict(zip(b,coefficients)))-sp.Matrix([0,1,scalar,0])*sp.Matrix([Z])
        difference = difference.subs(sub)
        if name == 'D':
            difference = difference.applyfunc(lambda value:sp.rem(value,x*x-sp.I*t*t,x))
        assert difference.applyfunc(sp.cancel) == sp.zeros(4,6)
        branch_reports.append({'name':name,'q':str(scalar),'specialization':str(sub),
                               'B':list(map(str,coefficients)),'Z':list(map(str,Z))})
    a,u,w,F,M,_ = candidates(0,0)
    values = dict.fromkeys(u[:16],0)
    values.update({u[2]:1,u[4]:t,u[8]:t*t})
    for name,scalar,Z,sub,coefficients in cases[:3]:
        mc = M.subs(values).subs(dict(zip(u[16:],coefficients))).subs(sub)
        if name == 'A':
            assert mc[5,:] == -sp.I*a**3/t*sp.eye(8)[4,:]
            assert mc[6,:] == -sp.I*a*a/t*sp.eye(8)[0,:]
        elif name == 'B':
            assert mc[5,:] == a**3*sp.eye(8)[5,:]
            assert mc[6,:] == a*a*sp.eye(8)[2,:]
        else:
            assert mc[:,2] == sp.Matrix([-a**3,0,0,0,0,0,0,0])
    positive = []
    for sign in (-1,1):
        scalar = sign*a*t
        coefficients = [0]*8+[0,0,0,1,0,scalar,scalar**2,0]
        wc = w.subs(values).subs(dict(zip(u[16:],coefficients)))
        terms = [{(0,0):1,(3,3):a**3},{(0,1):1,(1,0):t},
                 {(2,3):1,(3,2):scalar},{(2,0):1,(0,2):-a*t},
                 {(1,2):1,(2,1):a**3*t*t},{(1,3):1,(3,1):a/scalar}]
        R = sp.Matrix(16,6,lambda i,j:terms[j].get(divmod(i,4),0))
        pivots = [0,1,11,8,6,7]
        assert R[pivots,:] == sp.eye(6)
        fc = sp.Matrix(16,16,list(wc))
        def reduce(value):
            numerator,denominator = sp.cancel(value).as_numer_denom()
            return sp.rem(numerator*sp.invert(denominator,a**4+1,a,domain=sp.QQ.frac_field(t)),a**4+1,a,domain=sp.QQ.frac_field(t))
        assert (fc-R*fc[pivots,:]).applyfunc(reduce) == sp.zeros(16)
        positive.append({'q':str(scalar),'relations':str(R),'known_family': 'F_(a,-a*t)' if sign == -1 else 'F_(-a,1/t)'})
    quartic = full_quartic_obstruction(a,u,F,t)
    exception = t*(t*t+1)*(t**4+1)*(t**3-1)*(t**4-sp.I)*(t**5+sp.I)
    report = {'status':'PASS','scope':'All t Smith ranks in L_full/L_line; every L_line target outside the explicit finite exceptional set is a known F algebra.',
              'smith':smith_reports,'constraint_matrix':str(C),'constraint_unit_minor':'t^3',
              'jordan_minor':str(jordan_det),'exception_polynomial':str(exception),
              'branches':branch_reports,'positive_branches':positive,'full_quartic_obstruction':quartic,
              'exclusions':'A/B contain SX/XS or SY/YS cycles; C contains X^2. Non-square diagonal Q requires t^2=-1 or t^4=-1.',
              'remaining':'All roots of the exception polynomial, full and resonant L charts, rank (3,3), global coverage and independent audit.'}
    (root/'certificates/l_generic22_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all-parameter Smith ranks and complete generic L_line reduction to F')


if __name__ == '__main__':
    main()
