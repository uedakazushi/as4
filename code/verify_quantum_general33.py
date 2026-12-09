"""Exclude every quantum hyperplane ratio p other than +/-i at a^4=-1.

Special roots were handled by prior verifiers. Here p*(p^16-1) is a unit.
Every localization is checked, including reciprocal coverage of the last chart.
"""
from itertools import combinations
from pathlib import Path
import json,random
import sympy as s
from sympy.polys.rings import ring,PolyElement
from sympy.polys.groebnertools import groebner
from sympy.matrices.normalforms import smith_normal_form
from verify_quantum_eighth33 import compatibility,determinant
from verify_quantum_i33_reduction import maximal_minors
from quantum_general33_module import verify_module


def main():
    a,p,c,T,N=compatibility();x,y,z,v=s.symbols('x y z v');r0,r1=s.symbols('r0 r1')
    base=s.Poly(p*(p**16-1),p,domain=s.QQ_I)
    canonical=lambda e:s.expand(s.cancel(e))
    def uni(e):return s.Poly(e,p,domain=s.QQ_I)
    def parts(e):
        n,d=s.cancel(e).as_numer_denom();return [uni(n),uni(d)]
    def outside_base(f):
        f=f.sqf_part().monic();return f.exquo(s.gcd(f,base)).monic()
    def assert_base(expressions):
        for e in expressions:
            for f in parts(e):assert not f.is_zero and outside_base(f).degree()==0,s.factor(f.as_expr())
    def units(matrix,variables,basis=None):
        matrix=matrix.applyfunc(canonical)
        B=s.eye(matrix.cols) if basis is None else basis;piv=[]
        while True:
            loc=next(((i,j) for i in range(matrix.rows) for j in range(matrix.cols)
                      if matrix[i,j]!=0 and not(matrix[i,j].free_symbols & set(variables))),None)
            if loc is None:break
            i,j=loc;val=matrix[i,j];assert not val.has(s.nan,s.zoo,s.oo);piv.append(val)
            rr=[k for k in range(matrix.rows) if k!=i];cc=[k for k in range(matrix.cols) if k!=j]
            B=(B[:,cc]-B[:,j]*matrix[i,cc]/val).applyfunc(canonical)
            matrix=(matrix[rr,cc]-matrix[rr,j]*matrix[i,cc]/val).applyfunc(canonical)
        return matrix,B,piv
    reports={}
    # Grassmann charts 02,12,13: an everywhere invertible 12-column elimination.
    for name,cs in {'02':[1,x,0,y,0,0,1,z],'12':[0,1,0,x,0,0,1,y],'13':[0,1,x,0,0,0,0,1]}.items():
        mat=N.subs(dict(zip(c,cs)));rr=list(range(16));cc=list(range(12))
        if name=='12':random.Random(1).shuffle(rr);random.Random(101).shuffle(cc)
        variables=sorted(set().union(*(s.sympify(e).free_symbols for e in cs)),key=str)
        small,B,piv=units(mat[rr,cc],variables);assert small.cols==0;assert_base(piv)
        reports[name]={'pivots':list(map(str,piv)),'row_order':rr,'column_order':cc}
        print('verified chart',name,flush=True)
    # Two fixed charts have rank-one H for every kernel vector.
    for name,cs,column in [('23',[0,0,1,0,0,0,0,1],0),('03_origin',[1,0,0,0,0,0,0,1],1)]:
        small,B,piv=units(N.subs(dict(zip(c,cs))),[]);assert_base(piv)
        assert small==s.zeros(8,4)
        assert all(B[3*i+j,:]==s.zeros(1,4) for i in range(4) for j in range(3) if j!=column)
        reports[name]={'kernel_dimension':4,'H_only_column':column,'pivots':list(map(str,piv))}
    small,B,piv=units(N.subs(dict(zip(c,[1,0,1,0,0,0,0,1]))),[])
    assert small.cols==0;assert_base(piv)
    # Chart03 with x=1: two minors force y=Y, then a Smith form gives nullity one.
    small,B,piv=units(N.subs(dict(zip(c,[1,1,y,0,0,0,0,1]))),[y]);assert_base(piv)
    Y=(1-s.I)*(p+s.I)*(p*p-s.I)/(2*(p-s.I));F=(p-s.I)*(y-Y)
    nonzero=[s.cancel(e) for e in maximal_minors(small) if s.cancel(e)!=0]
    expected=[s.I*(p+1)*(y-p*p+p-1)*F,(p-s.I)*(y-p)*F]
    assert len(nonzero)==2 and all(s.cancel(e-f)==0 for e,f in zip(nonzero,expected))
    assert s.expand((y-p*p+p-1)-(y-p)+(p-1)**2)==0
    mat=N.subs(dict(zip(c,[1,1,Y,0,0,0,0,1])));rows=[];denoms=[]
    for row in mat.tolist():
        dd=s.lcm([s.denom(s.cancel(e)) for e in row]);denoms.append(dd);rows.append([s.cancel(dd*e) for e in row])
    assert_base(denoms);SM=smith_normal_form(s.Matrix(rows),domain=s.QQ_I.poly_ring(p));diag=[SM[j,j] for j in range(12)]
    assert sum(e!=0 for e in diag)==11;assert_base([e for e in diag if e!=0])
    h=s.zeros(12,1);h[0]=1;h[1]=-(1+s.I)/(p+s.I)
    assert (mat*h).applyfunc(s.cancel)==s.zeros(16,1)
    reports['03_x1']={'Y':str(Y),'smith_diagonal':list(map(str,diag)),'H_first_row':[str(h[j]) for j in range(3)]}
    print('verified chart03 and23',flush=True)
    # First eight constant pivots in chart01, before normalizing z.
    M0,K0,piv0=units(N.subs(dict(zip(c,[1,0,x,y,0,1,z,v]))),[x,y,z,v]);assert M0.shape==(8,4);assert_base(piv0)
    for name,sub,variables in [('x0v1',{z:0,x:0,v:1},[y]),('xv0y1',{z:0,x:0,v:0,y:1},[])]:
        small,B,piv=units(M0.subs(sub),variables,K0.subs(sub));assert small.cols==0;assert_base(piv)
        reports['01_z0_'+name]={'pivots':list(map(str,piv))}
    assert T.subs(dict(zip(c,[1,0,0,0,0,1,0,0])))[2,:]==s.zeros(1,8)
    small,B,piv=units(M0.subs({z:0,x:1}),[y,v],K0.subs({z:0,x:1}));assert_base(piv)
    rows=[];rowden=[]
    for row in small.tolist():
        dd=s.lcm([s.denom(s.cancel(e)) for e in row]);rowden.append(dd);rows.append([s.cancel(dd*e) for e in row])
    assert_base(rowden);minors=maximal_minors(s.Matrix(rows));D=s.QQ_I.frac_field(p);R,*_=ring((y,v),D,order='lex')
    polynomials=[R.from_expr(e) for e in minors if e!=0];assert all(co.denom.is_ground for f in polynomials for co in f.values())
    bad_lists=[];counts=[]
    for reverse in [False,True]:
        inverted=[];original=PolyElement.monic
        def tracked(f):
            if f.ring==R and f and not f.LC.numer.is_ground:inverted.append(uni(f.LC.numer.as_expr()))
            return original(f)
        PolyElement.monic=tracked
        try:
            pols=[f.monic() for f in (list(reversed(polynomials)) if reverse else polynomials)]
            G=groebner(pols,R)
        finally:PolyElement.monic=original
        assert G==[R.one]
        bad_lists.append(list({outside_base(f).as_expr():outside_base(f) for f in inverted if outside_base(f).degree()>0}.values()))
        counts.append(len(inverted))
    assert all(s.gcd(f,g).degree()==0 for f in bad_lists[0] for g in bad_lists[1])
    reports['01_z0_x1']={'groebner_result':'1 in both generator orders','recorded_inversions':counts,
                        'remaining_pole_lists':[list(map(lambda f:str(f.as_expr()),row)) for row in bad_lists]}
    print('verified all chart01 z=0 specializations',flush=True)
    # Last chart z=1: reconstruct the original residual and every kernel vector.
    M,K,piv=units(M0.subs(z,1),[x,y,v],K0.subs(z,1));assert M.shape==(6,2);assert_base(piv)
    data=json.loads(Path('certificates/quantum_general33_system.json').read_text())
    matrix=lambda key:s.Matrix([[s.sympify(e) for e in row] for row in data[key]])
    assert (M-matrix('residual_matrix')).applyfunc(s.cancel)==s.zeros(6,2)
    assert (K-matrix('kernel_reconstruction')).applyfunc(s.cancel)==s.zeros(12,2)
    Gexpr=[s.sympify(e) for e in data['candidate_groebner_basis']]
    linear=[e for e in Gexpr if s.Poly(e,r0,r1).total_degree()==1];assert len(linear)==6
    L=s.Matrix([[s.Poly(e,r0,r1).coeff_monomial(r0),s.Poly(e,r0,r1).coeff_monomial(r1)] for e in linear])
    Mclear=matrix('cleared_module_rows');Lclear=matrix('cleared_target_rows');scales=[]
    for key,original,cleared in [('source_row_denominators',M,Mclear),('target_row_denominators',L,Lclear)]:
        ds=[s.sympify(e) for e in data[key]];scales+=ds
        assert (s.diag(*ds)*original-cleared).applyfunc(s.cancel)==s.zeros(6,2)
    den,modreport=verify_module(Mclear,Lclear,p,data['selection'],'certificates/quantum_general33_module.json.gz')
    print('verified all original module identities',modreport,flush=True)
    R,*_=ring((x,y,v,r0,r1),D,order='grevlex')
    def cv(e):return R.from_dict({mon:D.from_sympy(co) for mon,co in s.Poly(e,x,y,v,r0,r1).terms()})
    G=[cv(e) for e in Gexpr];assert len(G)==8 and all(f.LC==D.one for f in G)
    # The remaining quadratic and cubic generators are explicit consequences of the six linear ones.
    co=s.Poly(Gexpr[6],x,y,v,r0,r1).coeff_monomial(v*r1)
    first=cv(Gexpr[3]*r1-Gexpr[6]*r0+co*Gexpr[5]*r1)
    alpha=-2*p*p*(p-1)**2/((p*p-s.I)*(p**4+(s.I-1)*p**3-1)**2)
    assert first==cv(alpha*Gexpr[2])
    co=s.Poly(Gexpr[5],x,y,v,r0,r1).coeff_monomial(v*r1)
    beta=s.I*(p*p-s.I)*(p**4+(s.I-1)*p**3-1)/(2*p)
    assert cv(Gexpr[5]*r1*r1-(r0+co*r1)*Gexpr[2])==cv(beta*Gexpr[0])
    H=s.Matrix(4,3,K*s.Matrix([r0,r1]));hh=[[cv(e) for e in row] for row in H.tolist()]
    for jj in combinations(range(4),3):assert determinant([hh[i] for i in jj],R).rem(G)==R.zero
    # All divisors in these reductions are 1; include every displayed coefficient pole and scale.
    poles=den
    for f in G+[e for row in hh for e in row]:
        for co in f.values():poles=s.lcm(poles,uni(co.denom.as_expr()))
    for e in scales+[alpha,beta]:
        for f in parts(e):poles=s.lcm(poles,f)
    poles=s.lcm(poles,base).sqf_part().monic()
    reciprocal=s.Poly.from_list(poles.all_coeffs()[::-1],p,domain=s.QQ_I)
    common=s.gcd(poles,reciprocal);assert common.monic()==uni(p**16-1)
    reports['01_z1']={'module':modreport,'pole_polynomial':str(poles.as_expr()),
                      'reciprocal_gcd':str(s.factor(common.as_expr(),extension=s.I)),
                      'quadratic_membership_factor':str(alpha),'cubic_membership_factor':str(beta),
                      'all_four_H_minors':'zero by monic polynomial division'}
    swap=s.Matrix([[0,1],[1,0]]);Q=s.Matrix([[0,1],[-p,0]])
    assert swap.T*Q*swap==-p*Q.subs(p,1/p)
    t=s.symbols('t',nonzero=True);plane=s.Matrix([[1,0,x,y],[0,1,z,v]])
    assert s.diag(1,1/t)*plane*s.diag(1,t,t*t,t**3)==s.Matrix([[1,0,t*t*x,t**3*y],[0,1,t*z,t*t*v]])
    output={'status':'PASS','generic_assumption':'p !=0 and p^16 !=1','result':'Only quantum ratios +/-i can occur after the separately verified special values are included.',
            'independent_audit':'pending','charts':reports}
    Path('certificates/quantum_general33_certificate.json').write_text(json.dumps(output,indent=2)+'\n')
    print('PASS: all general quantum hyperplanes excluded, with every specialization and reciprocal coverage.')

if __name__=='__main__':main()
