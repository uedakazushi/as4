"""Exclude rank-(3,3) hyperplanes with symmetric nondegenerate annihilator xy+yx."""
from pathlib import Path
from itertools import combinations
import json
import sympy as sp
from verify_double_jordan22 import candidates
from verify_clifford_ore_repeated import modular_pivots
from verify_quantum_i33_reduction import unit_reduce,maximal_minors


def compatibility():
    a,u,w,F,M,_=candidates(0,0);c=sp.symbols('c:8');h=sp.symbols('h:12')
    A1=[c[0],c[1],-c[1],c[2],c[1],-c[2],c[2],c[3]];A2=[c[4],c[5],-c[5],c[6],c[5],-c[6],c[6],c[7]]
    values={u[2*j]:A1[j] for j in range(8)}|{u[2*j+1]:A2[j] for j in range(8)}
    domain=sp.QQ_I.frac_field(*c,*h)
    def red(e):
        n,d=sp.cancel(e).as_numer_denom()
        return sp.factor(sp.rem(n*sp.invert(d,a*a-sp.I,a,domain=domain),a*a-sp.I,a,domain=domain))
    T=M.subs(values)[[0,2,3],:].applyfunc(red)
    assert M.subs(values)[1,:]+M.subs(values)[2,:]==sp.zeros(1,8)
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
    a,u,w,F,M,c,h,T,mapB,N,rows=compatibility();x,y,z,v,t=sp.symbols('x y z v t')
    # Diagonal U scaling has weights 0,1,2,3 after a common scalar.
    weights=sp.diag(1,t,t*t,t**3)
    plane=sp.Matrix([[1,0,x,y],[0,1,z,v]])
    assert sp.diag(1,1/t)*plane*weights==sp.Matrix([[1,0,x*t*t,y*t**3],[0,1,z*t,v*t*t]])
    plane03=sp.Matrix([[1,x,y,0],[0,0,0,1]])
    assert sp.diag(1,t**-3)*plane03*weights==sp.Matrix([[1,x*t,y*t*t,0],[0,0,0,1]])
    charts={'01_z0':[1,0,x,y,0,1,0,v],'01_z1':[1,0,x,y,0,1,1,v],
            '02':[1,x,0,y,0,0,1,z],'03':[1,x,y,0,0,0,0,1],
            '12':[0,1,0,x,0,0,1,y],'13':[0,1,x,0,0,0,0,1],
            '23':[0,0,1,0,0,0,0,1]}
    reports=[]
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
            gb=sp.groebner(maximal_minors(small),*variables,domain=sp.QQ_I,order='lex')
            necessary={'01_z0':[y**4,(v-x)**4],
                       '01_z1':[y**4,x*x,(v+1)**2-y*y],
                       '03':[x*x*(x*x+y)**2,y*y*(x*x+y)**2]}[name]
            assert all(gb.reduce(sp.expand(e))[1]==0 for e in necessary)
            report.update(necessary_equations=list(map(str,necessary)),lex_basis=list(map(str,gb)))
        reports.append(report)
    cases={'01_z0':[1,0,x,0,0,1,0,x],
           '01_z1':[1,0,0,0,0,1,1,-1],
           '03_origin':[1,0,0,0,0,0,0,1],
           '03_nonzero':[1,1,-1,0,0,0,0,1],
           '23':[0,0,1,0,0,0,0,1]}
    kernels=[]
    for name,cs in cases.items():
        matrix=N.subs(dict(zip(c,cs)));basis=matrix.nullspace();B=sp.Matrix.hstack(*basis)
        small,pivots=unit_reduce(matrix,[x])
        assert small==sp.zeros(*small.shape) and len(pivots)+len(basis)==12
        # Constant pivots prove the same nullity at EVERY value of x.
        assert all(not sp.denom(sp.cancel(e)).free_symbols for e in B)
        free_rows=[r for r in range(B.rows) if any(B[r,j]==1 and all(B[r,k]==0 for k in range(B.cols) if k!=j) for j in range(B.cols))]
        assert B[free_rows,:].rank()==len(basis)
        assert (matrix*B).applyfunc(sp.expand)==sp.zeros(16,len(basis))
        params=sp.symbols('t:'+str(len(basis)));H=sp.Matrix(4,3,B*sp.Matrix(params))
        minors=[sp.expand(H[list(rr),:].det()) for rr in combinations(range(4),3)]
        assert minors==[0]*4
        kernels.append({'case':name,'A_coefficients':list(map(str,cs)),
                        'full_kernel_H':str(H),'kernel_dimension':len(basis),
                        'constant_pivots':list(map(str,pivots)),'rank_three_minors':list(map(str,minors))})
    report={'status':'PASS','scope':'Every rank-(3,3) target with annihilator congruent to xy+yx is excluded.',
            'coefficient_ring':'Q(i), i=a^2; both embeddings cover all four a^4=-1.',
            'charts':reports,'full_kernels':kernels,
            'coverage':'Six Grassmannian charts; z=0/nonzero split in01 and x=0/nonzero split in03; every resulting kernel has rank H<=2.',
            'remaining':'Other nonzero quantum ratios except +/-i, square hyperplanes, independent audit, global coverage.'}
    (root/'certificates/quantum_symmetric33_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: symmetric nondegenerate rank-three hyperplanes excluded in every chart and specialization')


if __name__=='__main__':main()
