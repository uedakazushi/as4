"""Exclude every independent L_t chart at t=1, t=-i and t=i."""
from itertools import combinations
import json
from pathlib import Path
import sympy as sp
from verify_double_jordan22 import candidates
from verify_x_full22 import exact_hilbert


def main():
    root = Path(__file__).resolve().parents[1]
    b,t,q,z = sp.symbols('b:16'),sp.symbols('t'),sp.symbols('q:4'),sp.symbols('z:6')
    r,h,k = sp.symbols('r h k')
    I = sp.I
    source = json.loads((root/'certificates/semisimple22_reduction_certificate.json').read_text())
    chart = next(c for c in source['all_sixteen_B_coefficients_retained'] if c['name'] == 'L_full')
    LL = sp.sympify(chart['rank_one_residual'],locals={'Matrix':sp.Matrix,'I':I,'t':t,**{str(v):v for v in b}})
    reports,models = [],{}
    for name,value in [('one',sp.Integer(1)),('minus_i',-I),('plus_i',I)]:
        L = LL.subs(t,value)
        N = sp.Matrix(list(L)).jacobian(b)
        assert N.rank() == (15 if name == 'plus_i' else 16)
        equations = [(v.T*sp.Matrix(list(sp.Matrix(q)*sp.Matrix([z]))))[0] for v in N.T.nullspace()]
        C,_ = sp.linear_eq_to_matrix(equations,z)
        minors = [sp.factor(C[list(rows),:].det()) for rows in combinations(range(C.rows),6)]
        Qreports = []
        for j in range(3):
            substitution = {q[k]:0 for k in range(j)}|{q[j]:1}
            gb = sp.groebner([f.subs(substitution) for f in minors],*q[j+1:],domain=sp.QQ_I,order='lex')
            if j == 0:
                consequences = [(q[1]-q[2])**2]
                if name == 'one':consequences.append((q[2]**2-q[3])**2)
            elif j == 1:
                consequences = {'one':[(q[2]-I)**2*(q[2]**2+I)],
                                'minus_i':[(q[2]-1)*(q[2]-I)*(q[2]+I)**2],
                                'plus_i':[(q[2]+1)**2*(q[2]-1)*(q[2]+I),(q[2]-1)*(q[2]+I)*q[3]**2]}[name]
            else:consequences = [sp.Integer(1)]
            assert all(gb.reduce(sp.expand(f))[1] == 0 for f in consequences)
            Qreports.append({'patch':str(substitution),'basis':list(map(str,gb)),'consequences':list(map(str,consequences))})
        models[name] = (L,N,C)
        reports.append({'t':str(value),'Q_patches':Qreports,'constraints':str(C)})
    cases = [
        ('one',sp.Matrix([0,1,I,0]),[0,I*h,-(1+I)*h/2,0,h,r,0,0]+[0,0,0,0,0,(1+I)*h/2,0,0],
         [r,0,(1-I)*h/2,(1-I)*h/2,0,h],2),
        ('minus_i',sp.Matrix([1,0,0,1]),[-I*h,0,0,-I*h,0,I*h,-I*h,0]+[0]*8,
         [0,0,I*h,-(1+I)*h,0,h],1),
        ('minus_i',sp.Matrix([0,1,1,0]),[0,0,0,0,0,r,0,0]+[0]*8,
         [r,0,0,0,0,0],1),
        ('minus_i',sp.Matrix([0,1,I,0]),[0,-I*h,h,0,I*h,0,0,0]+[0]*8,
         [0,0,I*h,0,0,h],1),
        ('minus_i',sp.Matrix([0,1,-I,0]),[0,-I*h,r+h,0,I*h,0,0,0]+[0,0,0,0,0,-I*r-2*I*h,0,0],
         [0,0,-I*r-I*h,r,0,h],2),
        ('plus_i',sp.Matrix([1,0,0,1]),[-I*h,0,0,-I*h,0,-I*h,-I*h,k]+[0]*8,
         [0,0,I*h,-(1+I)*h,0,h],2),
        ('plus_i',sp.Matrix([0,1,1,0]),[0,-I*h,-I*h,0,-I*h,0,0,k]+[0]*8,
         [0,0,I*h,-(1+I)*h,0,h],2),
        ('plus_i',sp.Matrix([0,1,-1,0]),[0,-I*h,I*h,0,-I*h,r,0,k]+[0]*8,
         [r,0,I*h,(-1+I)*h,0,h],3),
        ('plus_i',sp.Matrix([0,1,-I,0]),[0,0,r,0,0,0,0,k]+[0,0,0,0,0,-I*r,0,0],
         [0,0,-I*r,r,0,0],2)]
    a,u,w,F,M,_ = candidates(0,0)
    branch_reports,dimensions = [],[]
    def actual(name,coefficients):
        value = {'one':sp.Integer(1),'minus_i':-I,'plus_i':I}[name]
        values = dict.fromkeys(u,0)
        values.update({u[0]:1,u[3]:1,u[5]:value,u[9]:value**2})
        values.update(dict(zip(u[16:],coefficients)))
        return F.subs(values).subs(I,a*a),M.subs(values)
    for index,(name,Q,B,Z,dimension) in enumerate(cases):
        L,N,C = models[name]
        assert (L.subs(dict(zip(b,B)))-Q*sp.Matrix([Z])).applyfunc(sp.expand) == sp.zeros(4,6)
        augmented = N.row_join(-sp.kronecker_product(Q,sp.eye(6)))
        assert 22-augmented.rank() == dimension
        branch_reports.append({'t':name,'Q':str(Q),'B':list(map(str,B)),'residual_row':list(map(str,Z)),'dimension':dimension})
        if index in (1,2,3,5,6,7):
            _,mc = actual(name,B)
            column = 0 if index == 2 else 3
            assert mc[:,column] == sp.Matrix([-a**3,0,0,0,0,0,0,0])
    # For t=1, the two C roots have a rank-five witness from the full-chart
    # verifier; their restored B2 is zero, hence the same YZ-column square.
    for scalar in (a**3,-a**3):
        B = [0,1,scalar,0,scalar*scalar,0,0,0]+[0]*8
        residual = models['one'][0].subs(dict(zip(b,B))).subs(I,a*a)
        Q = sp.Matrix([0,1,scalar,0])
        assert (residual-Q*residual[1,:]).applyfunc(lambda v:sp.rem(v,a**4+1,a)) == sp.zeros(4,6)
        witness = -scalar**5*(scalar+1)*(scalar+a*a)/(scalar*scalar+1)
        numerator,denominator = sp.cancel(witness).as_numer_denom()
        assert sp.invert(numerator,a**4+1,a) is not None and sp.invert(denominator,a**4+1,a) is not None
        assert actual('one',B)[1][:,3] == sp.Matrix([-a**3,0,0,0,0,0,0,0])
    # Both nonzero amplitudes at t=1 normalize to (1,1).
    B = [sp.sympify(v).subs({r:1,h:1}) for v in cases[0][2]]
    dims,record = exact_hilbert(actual('one',B)[0],a,5)
    assert dims == [1,4,10,20,35,62]
    dimensions.append({'chart':'t=1,r=h=1','dimensions':dims,'ranks':record})
    # Keep the entire affine parameter line, including exceptional values.
    B = [sp.sympify(v).subs(h,1) for v in cases[4][2]]
    dims,record = exact_hilbert(actual('minus_i',B)[0],a,5,(r,))
    assert dims == [1,4,10,20,35,62]
    dimensions.append({'chart':'t=-i,h=1,r arbitrary','generic_dimensions':dims,'ranks':record,
                       'specialization':'All relation entries are polynomial in r; generic dim A5=62 implies dim A5>=62 for every r.'})
    B = [sp.sympify(v).subs({r:1,h:0}) for v in cases[4][2]]
    dims,record = exact_hilbert(actual('minus_i',B)[0],a,5)
    assert dims == [1,4,10,20,35,64]
    dimensions.append({'chart':'t=-i,h=0,r=1','dimensions':dims,'ranks':record})
    for kval,expected in [(0,[1,4,10,20,38,70]),(1,[1,4,10,20,35,64])]:
        B = [sp.sympify(v).subs({r:1,k:kval}) for v in cases[8][2]]
        dims,record = exact_hilbert(actual('plus_i',B)[0],a,5)
        assert dims == expected
        dimensions.append({'chart':f't=i,r=1,k={kval}','dimensions':dims,'ranks':record})
    report = {'status':'PASS','scope':'Every L_full target at t=1,-i,i is excluded, including the one-dimensional residual-map kernel at i.',
              'Q_classification':reports,'restored_branches':branch_reports,'Hilbert_exclusions':dimensions,
              'zero_boundaries':'At t=1,h=0 gives X^2; r=0 is the prior polynomial quartic branch. Zero residual is rank M=2.',
              'remaining':'Only t^2=-i or t^2+t+1=0 remain for L_full: four nonzero values. Other L charts, rank (3,3), independent audit and global coverage remain.'}
    (root/'certificates/l_full_three_values22_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all full L_t candidates at t=1,-i,i excluded, including the entire parameter line')


if __name__ == '__main__':
    main()
