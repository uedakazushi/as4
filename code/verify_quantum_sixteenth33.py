"""Exclude primitive sixteenth-root quantum hyperplanes in rank-(3,3)."""
from pathlib import Path
from itertools import combinations
import json
import sympy as sp
from sympy.polys.rings import ring
from sympy.polys.groebnertools import groebner
from verify_quantum_eighth33 import compatibility,determinant


def main():
    root=Path(__file__).resolve().parents[1]
    a,p,c,T,N=compatibility();b=sp.symbols('b');x,y,z,v=sp.symbols('x y z v');s=sp.symbols('s:12')
    swap=sp.Matrix([[0,1],[1,0]]);Q=sp.Matrix([[0,1],[-p,0]])
    assert swap.T*Q*swap==-p*Q.subs(p,1/p)
    t=sp.symbols('t',nonzero=True);weights=sp.diag(1,t,t*t,t**3)
    plane=sp.Matrix([[1,0,x,y],[0,1,z,v]])
    assert sp.diag(1,1/t)*plane*weights==sp.Matrix([[1,0,x*t*t,y*t**3],[0,1,z*t,v*t*t]])
    variables_all=(x,y,z,v,*s,*c);domain=sp.QQ.frac_field(*variables_all)
    def red(e):
        n,d=sp.cancel(e).as_numer_denom()
        assert not (d.free_symbols & set(variables_all))
        value=sp.expand(sp.rem(n*sp.invert(d,b**8+1,b,domain=domain),b**8+1,b,domain=domain))
        assert not value.has(sp.nan,sp.zoo,sp.oo)
        return value
    N=N.subs(p,b).subs(sp.I,b**4).applyfunc(red)
    K=sp.QQ.algebraic_field(sp.CRootOf(b**8+1,0))
    def cv(e):return K([K.dom.convert(co) for co in sp.Poly(red(e),b).all_coeffs()])
    def exco(e):return sum(sp.Rational(co.numerator,co.denominator)*b**(len(e.to_list())-1-j)
                          for j,co in enumerate(e.to_list()))
    def reduce_units(matrix,variables):
        matrix=matrix.applyfunc(red);basis=sp.eye(matrix.cols);pivots=[]
        while True:
            loc=next(((i,j) for i in range(matrix.rows) for j in range(matrix.cols)
                      if matrix[i,j]!=0 and not (matrix[i,j].free_symbols & set(variables))),None)
            if loc is None:break
            i,j=loc;value=matrix[i,j];assert cv(value)!=K.zero;pivots.append(value)
            rows=[r for r in range(matrix.rows) if r!=i];cols=[r for r in range(matrix.cols) if r!=j]
            basis=(basis[:,cols]-basis[:,j]*matrix[i,cols]/value).applyfunc(red)
            matrix=(matrix[rows,cols]-matrix[rows,j]*matrix[i,cols]/value).applyfunc(red)
        return matrix,basis,pivots
    charts={'01_z0':[1,0,x,y,0,1,0,v],'01_z1':[1,0,x,y,0,1,1,v],
            '02':[1,x,0,y,0,0,1,z],'03':[1,x,y,0,0,0,0,1],
            '12':[0,1,0,x,0,0,1,y],'13':[0,1,x,0,0,0,0,1],'23':[0,0,1,0,0,0,0,1]}
    reports=[]
    yr=7*b**7-6*b**6+b**5-b**3+6*b*b-7*b+5
    xr=-4*b**7+3*b**6-2*b**5+2*b**4-2*b*b+2*b-3
    vr=-3*b**7+3*b**3-3*b*b+2*b-3
    d=2*b**7+b**6-b**4-2*b**3+b*b+1
    c03=2*b**7-b**4+b*b;d03=6*b**6-b**4-4*b**3+4*b+1
    y03=red(-1/c03)
    assert cv(yr)!=K.zero and cv(d)!=K.zero and cv(c03)!=K.zero
    assert red(d03+c03*c03)==0
    for name,cs in charts.items():
        variables=sorted(set().union(*(sp.sympify(e).free_symbols for e in cs)),key=str)
        small,basis,pivots=reduce_units(N.subs(dict(zip(c,cs))),variables)
        report={'chart':name,'coefficients':list(map(str,cs)),'constant_pivots':list(map(str,pivots)),
                'residual_shape':list(small.shape)}
        if name in ['12','13']:
            assert len(pivots)==12
        elif name=='23':
            assert small==sp.zeros(*small.shape)
        else:
            R,*gens=ring(variables,K,order='lex')
            def poly(e):return R.from_dict({mon:cv(co) for mon,co in sp.Poly(e,*variables).terms()})
            def expr(f):return sp.expand(sum(exco(co)*sp.prod(t**n for t,n in zip(variables,mon)) for mon,co in f.items()))
            rows=[[poly(e) for e in row] for row in small.tolist()]
            minors=[determinant([rows[i] for i in rr],R) for rr in combinations(range(small.rows),small.cols)]
            G=groebner([f for f in minors if f],R)
            necessary={
                '01_z0':[x**5,y**4,v**4+(-7*b**7+19*b**6-7*b**5-14*b**4+18*b**3-18*b+14)*v*x**3],
                '01_z1':[y*y*(y-yr),
                    2*x+(-114*b**7+43*b**6+80*b**5-105*b**4+105*b*b-80*b-43)*y*y+(-2*b**7+b**6+2*b**5-b**4+b*b-2*b-1)*y,
                    2*v*y+(-2*b**7+3*b**6-3*b**4+2*b**3+b*b-4*b+1)*y*y+d*y,
                    2*v*v+d*v+(4*b**7-4*b**5+3*b**4+2*b**3-4*b*b+2*b+3)*y*y+(2*b**7-2*b**5-b**4+2*b*b-1)*y],
                '02':[z**3,y,2*x+(b**4-b**3+b-1)*z],
                '03':[y**3*(x*x+c03*y),x*x*y*(x*x+c03*y),x**6+d03*x*x*y*y]}[name]
            assert all(poly(e).rem(G)==R.zero for e in necessary)
            report.update(necessary_equations=list(map(str,necessary)),lex_basis=[str(expr(f)) for f in G])
            if name=='01_z1':
                assert len(G)==4
                for values in [{x:xr,y:yr,v:vr},{x:0,y:0,v:0},{x:0,y:0,v:-d/2}]:
                    assert all(red(e.subs(values))==0 for e in necessary)
        reports.append(report);print('chart',name,'certified',flush=True)
    # p^4=i suffices by inversion; the Nakayama eigenvalue is +/-b^2.
    cases={'01_z0_origin':[1,0,0,0,0,1,0,0],
           '01_z1_y0v0':[1,0,0,0,0,1,1,0],
           '01_z1_y0vnonzero':[1,0,0,0,0,1,1,-d/2],
           '01_z1_yroot':[1,0,xr,yr,0,1,1,vr],
           '02_origin':[1,0,0,0,0,0,1,0],
           '03_origin':[1,0,0,0,0,0,0,1],
           '03_x1':[1,1,y03,0,0,0,0,1],
           '23':[0,0,1,0,0,0,0,1]}
    kernels=[]
    for name,cs in cases.items():
        variables=sorted(set().union(*(sp.sympify(e).free_symbols for e in cs))-{b},key=str)
        matrix=N.subs(dict(zip(c,cs)));small,B,pivots=reduce_units(matrix,variables)
        assert small==sp.zeros(*small.shape) and B.cols+len(pivots)==12
        assert (matrix*B).applyfunc(red)==sp.zeros(16,B.cols)
        free_rows=[r for r in range(B.rows) if any(B[r,j]==1 and all(B[r,k]==0 for k in range(B.cols) if k!=j) for j in range(B.cols))]
        assert B[free_rows,:].rank()==B.cols
        H=sp.Matrix(4,3,B*sp.Matrix(s[:B.cols]));minors=[red(H[list(rr),:].det()) for rr in combinations(range(4),3)]
        assert minors==[0]*4
        kernels.append({'case':name,'coefficients':list(map(str,cs)),'constant_pivots':list(map(str,pivots)),
                        'full_kernel_H':str(H),'rank_three_minors':list(map(str,minors))})
        print('kernel',name,'certified',flush=True)
    report={'status':'PASS','scope':'Every rank-(3,3) target with quantum annihilator xy-pyx and p^8=-1 is excluded.',
            'coefficient_ring':'Q[b]/(b8+1), i=b4; both a=+b² and a=-b²; inverse ratio handles p4=-i.',
            'charts':reports,'kernels':kernels,
            'normalizations':'Diagonal weights (x,y,z,v)->(t²x,t³y,tz,t²v) normalize z!=0 to1. In03 x!=0 becomes x=1.',
            'remaining':'Other quantum ratios, square hyperplanes, independent audit, global classification.'}
    (root/'certificates/quantum_sixteenth33_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all primitive sixteenth-root quantum ratios excluded, including every kernel jump')


if __name__=='__main__':main()
