"""All rank-three Jordan hyperplanes excluded after exact unipotent normalization."""
from pathlib import Path
from itertools import product,combinations
import json
import sympy as sp
from verify_double_jordan22 import candidates
from verify_clifford_ore_repeated import modular_pivots
from verify_quantum_i33_reduction import unit_reduce,maximal_minors


def main():
    root=Path(__file__).resolve().parents[1]
    a,u,w,F,M,_=candidates(0,0);c=sp.symbols('c:8');h=sp.symbols('h:12')
    x,y,z,v,t=sp.symbols('x y z v t')
    words=list(product(range(2),repeat=3));lower=sp.zeros(8)
    for col,word in enumerate(words):
        for j,letter in enumerate(word):
            if letter==0:lower[words.index(word[:j]+(1,)+word[j+1:]),col]+=1
    v0=sp.Matrix([1,-2,-1,2,0,0,0,0])
    cubic=sp.Matrix.hstack(v0,lower*v0/3,lower**2*v0/6,lower**3*v0/6)
    Q=sp.Matrix([[1,1],[-1,0]]);P=sp.Matrix([[1,0],[t,1]])
    assert P.det()==1 and P.inv().T*Q*P.inv()==Q
    constraint=sp.Matrix([[1,0,1,0,-1,0,0,0],[1,1,-1,0,0,0,0,0],
                          [0,1,0,1,0,-1,0,0],[0,0,0,0,1,1,-1,0]])
    assert constraint.rank()==4 and cubic[[0,1,3,7],:].det()!=0
    assert constraint*cubic==sp.zeros(4)
    shear=sp.Matrix([[1,0,0,0],[3*t,1,0,0],[3*t*t,2*t,1,0],[t**3,t*t,t,1]])
    assert (sp.kronecker_product(P,P,P)*cubic-cubic*shear).applyfunc(sp.expand)==sp.zeros(8,4)
    original={'01':[1,0,x,y,0,1,z,v],'02':[1,x,0,y,0,0,1,z],
              '03':[1,x,y,0,0,0,0,1],'12':[0,1,0,x,0,0,1,y],
              '13':[0,1,x,0,0,0,0,1],'23':[0,0,1,0,0,0,0,1]}
    choices={'01':-z/2,'02':-z,'03':-x/3,'12':-y,'13':-x/2,'23':0}
    zeros={'01':[(1,2)],'02':[(1,3)],'03':[(0,1)],'12':[(1,3)],'13':[(0,2)],'23':[]}
    normalizations=[]
    for name,cs in original.items():
        changed=sp.Matrix(2,4,cs)*shear.T;changed=changed.subs(t,choices[name])
        pivots=list(map(int,name));small=changed[:,pivots];assert small.det()==1
        normalized=(small.inv()*changed).applyfunc(sp.expand)
        assert normalized[:,pivots]==sp.eye(2)
        assert all(normalized[i,j]==0 for i,j in zeros[name])
        assert all(not sp.denom(sp.cancel(e)).free_symbols for e in normalized)
        normalizations.append({'chart':name,'shear_parameter':str(choices[name]),
                               'row_change_determinant':'1','normalized_rows':str(normalized)})
    A1=cubic*sp.Matrix(c[:4]);A2=cubic*sp.Matrix(c[4:])
    vals={u[2*j]:A1[j] for j in range(8)}|{u[2*j+1]:A2[j] for j in range(8)}
    domain=sp.QQ_I.frac_field(*c,*h)
    def red(e):
        n,d=sp.cancel(e).as_numer_denom()
        return sp.factor(sp.rem(n*sp.invert(d,a*a-sp.I,a,domain=domain),a*a-sp.I,a,domain=domain))
    top=M.subs(vals)[:4,:].applyfunc(red)
    assert (top[0,:]+top[1,:]-top[2,:]).applyfunc(sp.expand)==sp.zeros(1,8)
    T=top[[0,2,3],:]
    mapB=sp.Matrix(list(M[4:,:])).jacobian(u[16:]);ann=sp.Matrix.hstack(*mapB.T.nullspace()).T
    assert mapB.rank()==16 and ann.rows==16 and ann*mapB==sp.zeros(16)
    selected=modular_pivots(mapB.subs(a,2).T)
    sp.invert(sp.rem(sp.expand(mapB[selected,:].det()),a**4+1,a),a**4+1,a)
    N=(ann*sp.Matrix(list(sp.Matrix(4,3,h)*T))).jacobian(h).applyfunc(red)
    for row in range(N.rows):
        if all(e==0 or sp.Poly(e,a).coeff_monomial(1)==0 for e in N[row,:]):
            N[row,:]=N[row,:].applyfunc(lambda e:red(e/a))
    assert all(a not in e.free_symbols for e in N)
    charts={'01':[1,0,x,y,0,1,0,v],'02':[1,x,0,y,0,0,1,0],
            '03':[1,0,y,0,0,0,0,1],'12':[0,1,0,x,0,0,1,0],
            '13':[0,1,0,0,0,0,0,1],'23':[0,0,1,0,0,0,0,1]}
    reports=[]
    for name,cs in charts.items():
        variables=sorted(set().union(*(sp.sympify(e).free_symbols for e in cs)),key=str)
        small,pivots=unit_reduce(N.subs(dict(zip(c,cs))),variables)
        report={'chart':name,'constant_pivots':list(map(str,pivots)),'residual_shape':list(small.shape)}
        if name in ['02','12','13']:assert len(pivots)==12
        elif name=='23':assert small==sp.zeros(*small.shape)
        else:
            gb=sp.groebner(maximal_minors(small),*variables,domain=sp.QQ_I,order='lex')
            expected=[v-sp.Rational(7,12),x+sp.Rational(3,4),y+sp.I] if name=='01' else [y-3]
            assert list(gb)==expected
            report['exact_lex_basis']=list(map(str,gb))
        reports.append(report)
    kernels=[]
    for name,cs in [('01',[1,0,-sp.Rational(3,4),-sp.I,0,1,0,sp.Rational(7,12)]),
                   ('03',[1,0,3,0,0,0,0,1]),('23',[0,0,1,0,0,0,0,1])]:
        matrix=N.subs(dict(zip(c,cs)));basis=matrix.nullspace();B=sp.Matrix.hstack(*basis)
        assert (matrix*B).applyfunc(sp.expand)==sp.zeros(16,len(basis))
        assert matrix.rank()+len(basis)==12 and B.rank()==len(basis)
        params=sp.symbols('s:'+str(len(basis)));H=sp.Matrix(4,3,B*sp.Matrix(params))
        assert all(sp.expand(H[list(rr),list(cc)].det())==0 for rr in combinations(range(4),2) for cc in combinations(range(3),2))
        kernels.append({'chart':name,'kernel_dimension':len(basis),'full_kernel_H':str(H),'all_two_by_two_minors':'zero'})
    report={'status':'PASS','scope':'No rank-(3,3) target has a Jordan hyperplane annihilator x²+xy-yx.',
            'cubic_basis':str(cubic),'unipotent_action':str(shear),'full_chart_normalizations':normalizations,
            'normalized_chart_certificates':reports,'complete_residual_kernels':kernels,
            'obstruction':'Every remaining H has rank at most one, whereas targets require rank three.',
            'remaining':'Other nonzero quantum ratios, square hyperplanes, independent audit and global classification.'}
    (root/'certificates/jordan_hyperplane33_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all Jordan hyperplanes excluded, with exact stabilizer normalizations and every kernel')


if __name__=='__main__':main()
