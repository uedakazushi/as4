"""Exhaust all six cubic Grassmannian charts at q=xy-a²yx; regularity remains open."""
from itertools import combinations, permutations
from pathlib import Path
import json
import sympy as sp
from verify_double_jordan22 import candidates
from verify_clifford_ore_repeated import modular_pivots
from verify_x_full22 import exact_hilbert


def compatibility():
    a,u,w,F,M,_=candidates(0,0); c=sp.symbols('c:8'); h=sp.symbols('h:12')
    A1=[c[0],-c[1],a*a*c[1],-c[2],c[1],a*a*c[2],c[2],c[3]]
    A2=[c[4],-c[5],a*a*c[5],-c[6],c[5],a*a*c[6],c[6],c[7]]
    values={u[2*j]:A1[j] for j in range(8)}|{u[2*j+1]:A2[j] for j in range(8)}
    domain=sp.QQ_I.frac_field(*c,*h)
    def red(v):
        n,d=sp.cancel(v).as_numer_denom()
        return sp.factor(sp.rem(n*sp.invert(d,a*a-sp.I,a,domain=domain),a*a-sp.I,a,domain=domain))
    T=M.subs(values)[[0,2,3],:].applyfunc(red)
    mapB=sp.Matrix(list(M[4:,:])).jacobian(u[16:])
    ann=sp.Matrix.hstack(*mapB.T.nullspace()).T
    assert mapB.rank()==16 and ann.rows==16 and ann*mapB==sp.zeros(16)
    rows=modular_pivots(mapB.subs(a,2).T)
    determinant=sp.rem(sp.expand(mapB[rows,:].det()),a**4+1,a)
    sp.invert(determinant,a**4+1,a)
    for e in ann:
        sp.invert(sp.denom(sp.cancel(e)),a**4+1,a)
    N=(ann*sp.Matrix(list(sp.Matrix(4,3,h)*T))).jacobian(h).applyfunc(red)
    for row in range(N.rows):
        if all(e==0 or sp.Poly(e,a).coeff_monomial(1)==0 for e in N[row,:]):
            N[row,:]=N[row,:].applyfunc(lambda e:red(e/a))
    assert all(a not in e.free_symbols for e in N)
    return a,u,w,F,M,c,h,T,mapB,N


def unit_reduce(matrix,variables):
    # factor() can preserve an unevaluated zero such as 0*(1+I).
    # Normalize every entry before testing for a nonzero constant pivot.
    def canonical(e):
        value=sp.expand(sp.cancel(e))
        assert not value.has(sp.nan,sp.zoo,sp.oo,-sp.oo)
        return value
    matrix=matrix.applyfunc(canonical); pivots=[]
    while True:
        loc=next(((i,j) for i in range(matrix.rows) for j in range(matrix.cols)
                  if matrix[i,j]!=0 and not(matrix[i,j].free_symbols & set(variables))),None)
        if loc is None:break
        i,j=loc;value=matrix[i,j]
        assert value!=0 and not value.has(sp.nan,sp.zoo,sp.oo)
        pivots.append(value)
        rows=[r for r in range(matrix.rows) if r!=i];cols=[r for r in range(matrix.cols) if r!=j]
        matrix=(matrix[rows,cols]-matrix[rows,j]*matrix[i,cols]/value).applyfunc(canonical)
    return matrix,pivots


def maximal_minors(matrix):
    n=matrix.cols
    signed=[(p,(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))) for p in permutations(range(n))]
    return [sp.expand(sum(sign*sp.prod(matrix[rows[i],p[i]] for i in range(n)) for p,sign in signed))
            for rows in combinations(range(matrix.rows),n)]


def main():
    root=Path(__file__).resolve().parents[1]
    # Regression: factor() may retain this zero as a nonzero-looking product.
    unevaluated_zero=sp.Mul(sp.Integer(0),1+sp.I,evaluate=False)
    residual,pivots=unit_reduce(sp.Matrix([[unevaluated_zero,1+sp.I],[0,0]]),[])
    assert pivots==[1+sp.I] and residual==sp.zeros(1,1)
    a,u,w,F,M,c,h,T,mapB,N=compatibility();x,y,z,v=sp.symbols('x y z v')
    charts={'01':[1,0,x,y,0,1,z,v],'02':[1,x,0,y,0,0,1,z],
            '03':[1,x,y,0,0,0,0,1],'12':[0,1,0,x,0,0,1,y],
            '13':[0,1,x,0,0,0,0,1],'23':[0,0,1,0,0,0,0,1]}
    chart_reports=[]
    for name,cs in charts.items():
        variables=sorted(set().union(*(sp.sympify(e).free_symbols for e in cs)),key=str)
        matrix=N.subs(dict(zip(c,cs)));small,pivots=unit_reduce(matrix,variables)
        report={'chart':name,'coefficients':list(map(str,cs)),'unit_pivots':list(map(str,pivots)),
                'residual_shape':list(small.shape)}
        if name in ('01','02','03','12'):
            # These are necessary equations for a nonzero compatible H, not a sufficiency test.
            gb=sp.groebner(maximal_minors(small),*variables,domain=sp.QQ_I,order='lex')
            necessary={'01':[y**4,v**4*z*(x-v)-2*sp.I*v**4*y,v**3*z**2*(4*sp.I*v+z*z)],
                       '02':[x*y,x*z], '03':[x**4*(x*x-sp.I*y),x*x*y*y*(x*x-sp.I*y)], '12':[y]}[name]
            assert all(gb.reduce(f)[1]==0 for f in necessary)
            report['necessary_equations']=list(map(str,necessary));report['groebner_basis']=list(map(str,gb))
        elif name=='13':assert len(pivots)==12
        else:assert small==sp.zeros(*small.shape)
        chart_reports.append(report)
        print('chart',name,'certified',flush=True)
    cases=[('finite',[1,0,x,0,0,1,0,1],{x:0}),
           ('01_v0_z1',[1,0,x,0,0,1,1,0],{x:0}),
           ('01_v0_z0_x1',[1,0,1,0,0,1,0,0],{}),
           ('01_v0_z0_x0',[1,0,0,0,0,1,0,0],{}),
           ('01_curve',[1,0,sp.I/4,0,0,1,1,sp.I/4],{}),
           ('02_x0',[1,0,0,y,0,0,1,z],{y:0,z:0}),
           ('02_yz0',[1,1,0,0,0,0,1,0],{}),
           ('03_x0_y1',[1,0,1,0,0,0,0,1],{}),
           ('03_x0_y0',[1,0,0,0,0,0,0,1],{}),
           ('03_exception',[1,1,-sp.I,0,0,0,0,1],{}),
           ('infinity',[0,1,0,x,0,0,1,0],{x:0}),
           ('23',[0,0,1,0,0,0,0,1],{})]
    kernel_reports=[]
    for name,cs,sample_values in cases:
        matrix=N.subs(dict(zip(c,cs)));basis=matrix.nullspace();B=sp.Matrix.hstack(*basis)
        assert (matrix*B).applyfunc(sp.cancel)==sp.zeros(matrix.rows,len(basis))
        # The basis has an identity in its free-coordinate rows, also at every specialization.
        free_rows=[r for r in range(B.rows) if any(B[r,j]==1 and all(B[r,k]==0 for k in range(B.cols) if k!=j) for j in range(B.cols))]
        assert B[free_rows,:].rank()==len(basis)
        assert all(sp.denom(sp.cancel(e)).free_symbols==set() for e in B)
        determinants=[];minor_reports=[]
        samples=[sample_values] if x not in sample_values else [{x:t} for t in (0,1,-1,2,3)]
        for sample_values_now in samples:
            def mod(e):
                num,den=sp.cancel(e.subs(sp.I,4)).as_numer_denom()
                return int(num)*pow(int(den)%17,-1,17)%17
            sample=matrix.subs(sample_values_now).applyfunc(mod)
            rows=modular_pivots(sample.T);cols=modular_pivots(sample[rows,:])
            assert len(rows)==12-len(basis)
            determinant=sp.factor(matrix[rows,cols].det())
            determinants.append(determinant);minor_reports.append({'rows':rows,'columns':cols,'determinant':str(determinant)})
            if not determinant.free_symbols:break
            if sp.gcd_list(determinants,x,extension=sp.I)==1:break
        if any(f.free_symbols for f in determinants):assert sp.gcd_list(determinants,x,extension=sp.I)==1
        else:assert determinants[0]!=0
        params=sp.symbols('t:'+str(len(basis)))
        H=sp.Matrix(4,3,B*sp.Matrix(params));minors=[sp.factor(H[list(rows),:].det()) for rows in combinations(range(4),3)]
        if name not in ('finite','03_exception','infinity'):assert all(f==0 for f in minors)
        if name=='finite':assert minors[0]==2*params[0]**3*(x-1) and minors[1:]==[0,0,0]
        if name=='infinity':assert minors[:3]==[0,0,0] and minors[3]==2*sp.I*params[0]**3*x
        kernel_reports.append({'case':name,'A_coefficients':list(map(str,cs)),'H':str(H),
                               'rank_three_minors':list(map(str,minors)),'uniform_rank_minors':minor_reports})
        print('kernel',name,'certified',flush=True)
    # Complete bad branch, after the nonzero diagonal normalizations described in the proof.
    A1=[1,-1,a*a,a*a,1,1,-a*a,0];A2=[0,0,0,0,0,0,0,1]
    badB=[-a**3,0,a,0,0,0,0,0,-a,a**3-a,a**3,0,a**3+a,0,0,0]
    values={u[2*j]:A1[j] for j in range(8)}|{u[2*j+1]:A2[j] for j in range(8)}|dict(zip(u[16:],badB))
    badR=F.subs(values).applyfunc(lambda e:sp.rem(sp.expand(e),a**4+1,a))
    def red_bad(e):
        num,den=sp.cancel(e).as_numer_denom()
        return sp.rem(num*sp.invert(den,a**4+1,a),a**4+1,a)
    badM=M.subs(values).applyfunc(red_bad);badTop=badM[[0,2,3],:]
    columns=modular_pivots(badTop.subs(a,2))
    sp.invert(red_bad(badTop[:,columns].det()),a**4+1,a)
    badH=(badM[4:,columns]*badTop[:,columns].inv()).applyfunc(red_bad)
    assert (badM[4:,:]-badH*badTop).applyfunc(red_bad)==sp.zeros(4,8)
    dimensions,record=exact_hilbert(badR,a,4);assert dimensions==[1,4,10,20,37]
    # Restored coefficients of both remaining normal forms, retaining every B coefficient.
    family_reports=[]
    finite_A1=[1,0,0,-x,0,a*a*x,x,0];finite_A2=[0,-1,a*a,0,1,0,0,1]
    finite_B=[0,a**3*(1-x),-a*(1+x),0,a**3*(x-1),0,0,0,a*x*(1-x),0,0,0,0,-2*a**3,0,0]
    infinity_A1=[0,-1,a*a,0,1,0,0,1];infinity_A2=[0,0,0,-1,0,a*a,1,0]
    infinity_B=[0,0,0,a**3,0,-a,-a**3,0,0,0,-2*a**3,0,0,0,0,-a]
    for name,first,second,BB in [('finite',finite_A1,finite_A2,finite_B),('infinity',infinity_A1,infinity_A2,infinity_B)]:
        values={u[2*j]:first[j] for j in range(8)}|{u[2*j+1]:second[j] for j in range(8)}|dict(zip(u[16:],BB))
        mc=M.subs(values).applyfunc(lambda e:sp.rem(sp.expand(e),a**4+1,a))
        domain=sp.QQ.frac_field(x)
        def red(vv):
            num,den=sp.cancel(vv).as_numer_denom()
            return sp.factor(sp.rem(num*sp.invert(den,a**4+1,a,domain=domain),a**4+1,a,domain=domain))
        top=mc[[0,2,3],:]
        assert (mc[1,:]-a*a*mc[2,:]).applyfunc(red)==sp.zeros(1,8)
        cols=modular_pivots(top.subs({a:2,x:2}))
        H=(mc[4:,cols]*top[:,cols].inv()).applyfunc(red)
        assert all(sp.denom(sp.cancel(e)).free_symbols==set() for e in H)
        assert (mc[4:,:]-H*top).applyfunc(red)==sp.zeros(4,8)
        def scalar_part(vv):
            poly=sp.Poly(red(vv),a)
            return sp.expand(sum(co*sp.I**(power[0]//2) for power,co in poly.terms()))
        # Each minor has a common parity in a, so removing its unit a leaves Q(i)[x].
        top_minors=[red(top[:,list(cc)].det()) for cc in combinations(range(8),3)]
        assert all(len({power[0]%2 for power,co in sp.Poly(e,a).terms() if co})<=1 for e in top_minors)
        assert sp.gcd_list([scalar_part(e) for e in top_minors],x,extension=sp.I)==1
        h_minors=[red(H[list(rr),:].det()) for rr in combinations(range(4),3)]
        assert all(len({power[0]%2 for power,co in sp.Poly(e,a).terms() if co})<=1 for e in h_minors)
        expected=x-1 if name=='finite' else sp.Integer(1)
        assert sp.gcd_list([scalar_part(e) for e in h_minors],x,extension=sp.I)==expected
        family_reports.append({'name':name,'A1':list(map(str,first)),'A2':list(map(str,second)),'B1_B2':list(map(str,BB))})
    report={'status':'PASS','scope':'Necessary exhaustive candidate reduction at qU=xy-a²yx; NOT a regularity classification.',
            'coefficient_matrix':str(N),'charts':chart_reports,'kernels':kernel_reports,
            'excluded_exception':{'dimensions':dimensions,'exact_quotient_record':record},'remaining_normal_forms':family_reports,
            'parameter':'lambda in P1 minus {1}; all finite lambda and infinity retained.',
            'known_existence':'lambda=0 is isomorphic to T_a by rescaling V.',
            'remaining':'Regularity at lambda!=0, other hyperplane parameters/types, independent audit and literature identification.'}
    (root/'certificates/quantum_i33_reduction_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: six quantum-i Grassmannian charts, complete kernels and the degree-four exception')


if __name__=='__main__':main()
