"""Exclude quantum hyperplanes p^4=-1 in the repeated a^4=-1 rank-(3,3) stratum."""
from pathlib import Path
from itertools import combinations
import json
import sympy as sp
from sympy.polys.rings import ring
from sympy.polys.groebnertools import groebner
from verify_double_jordan22 import candidates
from verify_clifford_ore_repeated import modular_pivots


def compatibility():
    a,u,w,F,M,_=candidates(0,0);p=sp.symbols('p');c=sp.symbols('c:8');h=sp.symbols('h:12')
    A1=[c[0],p*p*c[1],p*c[1],p*p*c[2],c[1],p*c[2],c[2],c[3]]
    A2=[c[4],p*p*c[5],p*c[5],p*p*c[6],c[5],p*c[6],c[6],c[7]]
    values={u[2*j]:A1[j] for j in range(8)}|{u[2*j+1]:A2[j] for j in range(8)}
    domain=sp.QQ_I.frac_field(p,*c,*h)
    def red(e):
        n,d=sp.cancel(e).as_numer_denom()
        return sp.expand(sp.rem(n*sp.invert(d,a*a-sp.I,a,domain=domain),a*a-sp.I,a,domain=domain))
    T=M.subs(values)[[0,2,3],:].applyfunc(red)
    assert M.subs(values)[1,:]-p*M.subs(values)[2,:]==sp.zeros(1,8)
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
    return a,p,c,T,N


def determinant(rows,R):
    """Division-free determinant by the subsets of used columns."""
    n=len(rows);values={0:R.one}
    for mask in range(1,1<<n):
        i=mask.bit_count()-1;value=R.zero;pos=0
        for j in range(n):
            if mask>>j&1:
                value+=(-1)**(i+pos)*rows[i][j]*values[mask^(1<<j)];pos+=1
        values[mask]=value
    return values[(1<<n)-1]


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
        value=sp.expand(sp.rem(n*sp.invert(d,b**4+1,b,domain=domain),b**4+1,b,domain=domain))
        assert not value.has(sp.nan,sp.zoo,sp.oo)
        return value
    N=N.subs(p,b).subs(sp.I,b*b).applyfunc(red)
    K=sp.QQ.algebraic_field(sp.CRootOf(b**4+1,0))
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
    reports=[];yr=10*b**3-10*b+14;xr=-4*b**3+3*b*b-3;vr=-b*b+2*b-1
    for name,cs in charts.items():
        variables=sorted(set().union(*(sp.sympify(e).free_symbols for e in cs)),key=str)
        small,basis,pivots=reduce_units(N.subs(dict(zip(c,cs))),variables)
        report={'chart':name,'coefficients':list(map(str,cs)),'constant_pivots':list(map(str,pivots)),
                'residual_shape':list(small.shape)}
        if name in ['12','13','23']:
            assert small==sp.zeros(*small.shape)
        else:
            R,*gens=ring(variables,K,order='lex')
            def poly(e):return R.from_dict({mon:cv(co) for mon,co in sp.Poly(e,*variables).terms()})
            def expr(f):return sp.expand(sum(exco(co)*sp.prod(t**n for t,n in zip(variables,mon)) for mon,co in f.items()))
            rows=[[poly(e) for e in row] for row in small.tolist()]
            minors=[determinant([rows[i] for i in rr],R) for rr in combinations(range(small.rows),small.cols)]
            G=groebner([f for f in minors if f],R)
            necessary={'01_z0':[x**6],
                       '01_z1':[v-vr, x+(-7*b**3-5*b*b+5)*y*y/4+(2*b**3+2*b*b-2)*y/4,y*y*(y-yr)],
                       '02':[x,y,z],'03':[y**4]}[name]
            assert all(poly(e).rem(G)==R.zero for e in necessary)
            report.update(necessary_equations=list(map(str,necessary)),lex_basis=[str(expr(f)) for f in G])
            if name=='01_z1':
                assert len(G)==3
                assert all(red(e.subs({x:xr,y:yr,v:vr}))==0 for e in necessary)
                assert all(red(e.subs({x:0,y:0,v:vr}))==0 for e in necessary)
        reports.append(report);print('chart',name,'certified',flush=True)
    # p^2=i suffices: exchanging X,Y takes p to p^-1, hence p^2=-i to p^2=i.
    # For p=b, the Nakayama eigenvalue is either b or -b; N depends only on i=a^2.
    origin=[1,0,0,0,0,1,0,0]
    assert T.subs(dict(zip(c,origin)))[2,:]==sp.zeros(1,8)
    cases={'01_z0_v1':[1,0,0,y,0,1,0,1],
           '01_z0_v0y1':[1,0,0,1,0,1,0,0],
           '01_z1_y0':[1,0,0,0,0,1,1,vr],
           '01_z1_yroot':[1,0,xr,yr,0,1,1,vr],
           '02_origin':[1,0,0,0,0,0,1,0],
           '03_origin':[1,0,0,0,0,0,0,1],
           '03_x1':[1,1,0,0,0,0,0,1],
           '12':[0,1,0,x,0,0,1,y],'13':[0,1,x,0,0,0,0,1],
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
    report={'status':'PASS','scope':'Every rank-(3,3) target with quantum annihilator xy-pyx and p^4=-1 is excluded.',
            'coefficient_ring':'Q[b]/(b4+1), i=b²; both a=+b and a=-b; inverse ratio handles p²=-i.',
            'charts':reports,'kernels':kernels,
            'excluded_rank_two_origin':{'coefficients':origin,'reason':'The third row of T vanishes identically; arbitrary rank-three H cannot repair rank(T)<=2.'},
            'normalizations':'Diagonal weights (x,y,z,v)->(t²x,t³y,tz,t²v) in01; after x=z=0 use v=1 or v=0,y=1 or the origin. In03 x!=0 becomes x=1.',
            'remaining':'Other quantum ratios, square hyperplanes, independent audit, global classification.'}
    (root/'certificates/quantum_eighth33_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all primitive eighth-root quantum ratios excluded, including every kernel jump')


if __name__=='__main__':main()
