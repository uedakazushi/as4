"""Complete rank-(3,3) exclusion when a hyperplane annihilator is xy."""
from pathlib import Path
from itertools import combinations
import json
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_double_jordan22 import candidates
from verify_clifford_ore_repeated import modular_pivots
from verify_quantum_i33_reduction import unit_reduce,maximal_minors
from verify_x_full22 import exact_hilbert


def compatibility():
    a,u,w,F,M,_=candidates(0,0);c=sp.symbols('c:8');h=sp.symbols('h:12')
    A1=[c[0],0,0,0,c[1],0,c[2],c[3]];A2=[c[4],0,0,0,c[5],0,c[6],c[7]]
    values={u[2*j]:A1[j] for j in range(8)}|{u[2*j+1]:A2[j] for j in range(8)}
    domain=sp.QQ_I.frac_field(*c,*h)
    def red(e):
        n,d=sp.cancel(e).as_numer_denom()
        return sp.factor(sp.rem(n*sp.invert(d,a*a-sp.I,a,domain=domain),a*a-sp.I,a,domain=domain))
    T=M.subs(values)[[0,2,3],:].applyfunc(red)
    assert M.subs(values)[1,:]==sp.zeros(1,8)
    mapB=sp.Matrix(list(M[4:,:])).jacobian(u[16:])
    ann=sp.Matrix.hstack(*mapB.T.nullspace()).T
    assert mapB.rank()==16 and ann.rows==16 and ann*mapB==sp.zeros(16)
    rows=modular_pivots(mapB.subs(a,2).T)
    sp.invert(sp.rem(sp.expand(mapB[rows,:].det()),a**4+1,a),a**4+1,a)
    N=(ann*sp.Matrix(list(sp.Matrix(4,3,h)*T))).jacobian(h).applyfunc(red)
    for row in range(N.rows):
        if all(e==0 or sp.Poly(e,a).coeff_monomial(1)==0 for e in N[row,:]):
            N[row,:]=N[row,:].applyfunc(lambda e:red(e/a))
    assert all(a not in e.free_symbols for e in N)
    return a,u,w,F,M,c,h,T,mapB,N,rows


def main():
    root=Path(__file__).resolve().parents[1]
    a,u,w,F,M,c,h,T,mapB,N,rows=compatibility();x,y,z,v=sp.symbols('x y z v')
    charts={'01_z0':[1,0,x,y,0,1,0,v],'01_z1':[1,0,x,y,0,1,1,v],
            '02':[1,x,0,y,0,0,1,z],'03':[1,x,y,0,0,0,0,1],
            '12':[0,1,0,x,0,0,1,y],'13':[0,1,x,0,0,0,0,1],
            '23':[0,0,1,0,0,0,0,1]}
    reports=[];gbs={}
    for name,cs in charts.items():
        variables=sorted(set().union(*(sp.sympify(e).free_symbols for e in cs)),key=str)
        small,pivots=unit_reduce(N.subs(dict(zip(c,cs))),variables)
        report={'chart':name,'A_coefficients':list(map(str,cs)),
                'constant_pivots':list(map(str,pivots)),'residual_shape':list(small.shape)}
        if name in ['02','12','13']:
            assert len(pivots)==12
        elif name=='23':
            assert small==sp.zeros(*small.shape)
        else:
            gb=sp.groebner(maximal_minors(small),*variables,domain=sp.QQ_I,order='lex');gbs[name]=gb
            if name=='01_z0':
                necessary=[x**5,y**4,v**4+v*x**3*(-5+5*sp.I)/4+x**4*(1-5*sp.I)/4]
            elif name=='03':
                necessary=[x**6+2*sp.I*x*x*y*y,x**4*y+(-1+sp.I)*x*x*y*y,
                           x*x*y**3+(-1+sp.I)*y**4]
            else:
                necessary=[y*y*(y-sp.I)*(y*y+(-1+sp.I)*y+sp.I/2)]
                assert len(gb.polys)==3
                assert sum(e.coeff(x)==1 for e in gb)==1 and sum(e.coeff(v)==1 for e in gb)==1
            assert all(gb.reduce(sp.expand(e))[1]==0 for e in necessary)
            report['necessary_equations']=list(map(str,necessary));report['lex_basis']=list(map(str,gb))
        reports.append(report)
    K=sp.QQ.algebraic_field(sp.CRootOf(a**4+1,0))
    def red(e):
        n,d=sp.cancel(sp.sympify(e).subs(sp.I,a*a)).as_numer_denom()
        return sp.factor(sp.rem(n*sp.invert(d,a**4+1,a),a**4+1,a))
    def cv(e):return K([K.dom.convert(co) for co in sp.Poly(red(e),a).all_coeffs()])
    def ex(e):return sum(sp.Rational(co.numerator,co.denominator)*a**(len(e.to_list())-1-j)
                         for j,co in enumerate(e.to_list()))
    gb=gbs['01_z1'];gx=next(e for e in gb if e.coeff(x)==1);gv=next(e for e in gb if e.coeff(v)==1)
    cases=[('01_origin',[1,0,0,0,0,1,0,0],False),
           ('03_origin',[1,0,0,0,0,0,0,1],False),
           ('03_nonzero',[1,1,(1+a*a)/2,0,0,0,0,1],False),
           ('23',[0,0,1,0,0,0,0,1],False)]
    for label,yy,keep in [('0',0,False),('i',a*a,False),
                         ('plus',(1-a*a+2*a**3)/2,True),('minus',(1-a*a-2*a**3)/2,True)]:
        xx=red((-gx+x).subs(y,yy));vv=red((-gv+v).subs(y,yy))
        assert all(red(e.subs({x:xx,y:yy,v:vv}))==0 for e in gb)
        if keep:
            assert red(xx-((1-a*a)*yy-1)/2)==0
            assert red(vv-(1-a*a-2*a*a*yy)/4)==0
        cases.append(('01_z1_y_'+label,[1,0,xx,yy,0,1,1,vv],keep))
    inverse=mapB[rows,:].inv();kernel_reports=[]
    for name,cs,keep in cases:
        matrix=N.subs(dict(zip(c,cs))).applyfunc(red)
        dm=DomainMatrix([[cv(e) for e in row] for row in matrix.tolist()],matrix.shape,K)
        basis=dm.nullspace().to_list();_,pivots=dm.rref()
        assert len(basis)==12-len(pivots)
        normalized=[]
        for row in basis:
            lead=next(e for e in row if e);normalized.append([ex(e/lead) for e in row])
        B=sp.Matrix.hstack(*[sp.Matrix(row) for row in normalized]);params=sp.symbols('t:'+str(len(basis)))
        assert (matrix*B).applyfunc(red)==sp.zeros(16,len(basis))
        H=sp.Matrix(4,3,B*sp.Matrix(params))
        minors=[sp.rem(sp.expand(H[list(rr),:].det()),a**4+1,a) for rr in combinations(range(4),3)]
        report={'case':name,'A_coefficients':list(map(str,cs)),'kernel_dimension':len(basis),
                'full_kernel_H':str(H),'rank_three_minors':list(map(str,minors))}
        if not keep:
            assert all(e==0 for e in minors)
        else:
            assert len(basis)==1 and any(e!=0 for e in minors)
            H=H.subs(params[0],1);top=T.subs(dict(zip(c,cs))).applyfunc(red)
            rhs=sp.Matrix(list(H*top));bb=(inverse*rhs[rows,:]).applyfunc(red)
            assert (mapB*bb-rhs).applyfunc(red)==sp.zeros(32,1)
            A1=[cs[0],0,0,0,cs[1],0,cs[2],cs[3]];A2=[cs[4],0,0,0,cs[5],0,cs[6],cs[7]]
            vals={u[2*j]:A1[j] for j in range(8)}|{u[2*j+1]:A2[j] for j in range(8)}|dict(zip(u[16:],bb))
            relation=F.subs(vals).applyfunc(red)
            dimensions,steps=exact_hilbert(relation,a,4)
            assert dimensions==[1,4,10,20,36]
            report.update(B1_B2=list(map(str,bb)),dimensions=dimensions,exact_quotient_steps=steps)
        kernel_reports.append(report)
    report={'status':'PASS','scope':'Every rank-(3,3) target with a hyperplane annihilator congruent to xy is excluded.',
            'coefficient_ring':'Q(i), followed by Q[a]/(a4+1) for every residual field and every embedding.',
            'charts':reports,'full_kernel_cases':kernel_reports,
            'normalizations':'In01, z!=0 is normalized to1 by diagonal U scaling; in03, x!=0 is normalized to1. A nonzero scalar H is absorbed by V and the top scalar.',
            'obstruction':'All kernels have H-rank at most two, except two branches whose exact quartic dimension is36.',
            'remaining':'Nonzero quantum ratios other than +/-i, square/Jordan hyperplanes, independent audit and global coverage.'}
    (root/'certificates/quantum_zero33_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: quantum ratio zero excluded in all Grassmannian charts and every residual root')


if __name__=='__main__':main()
