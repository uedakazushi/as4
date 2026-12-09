"""All rank-(3,3) targets with two square annihilators reduce to E.

Polynomial membership certificates are checked directly; Singular is not needed.
The two large discovery certificates are replaced by short branch calculations.
"""
from itertools import combinations
import json
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.groebnertools import groebner
from verify_double_jordan22 import candidates
from verify_clifford_ore_repeated import modular_pivots
from verify_x_full22 import exact_hilbert
from verify_fe_repeated_isomorphism import old_rules, relation_space, permutation_matrix


def setup():
    a,u,w,F,block,_=candidates(0,0)
    c=s.symbols('c:10'); x,y,z,v=s.symbols('x y z v')
    A=[0,0,c[0],c[1],0,c[2],c[3],c[4]]
    B=[0,0,c[5],c[6],0,c[7],c[8],c[9]]
    allowed=[2,3,5,6,7,10,11,13,14,15]
    sub={u[2*j]:A[j] for j in range(8)}|{u[2*j+1]:B[j] for j in range(8)}
    sub.update({u[16+j]:0 for j in range(16) if j not in allowed})
    top=block.subs(sub)[[1,2,3],:]
    lower=block.subs(sub)[[5,6,7],:]
    mb=s.Matrix(list(lower)).jacobian([u[16+j] for j in allowed])
    ann=s.Matrix.hstack(*mb.T.nullspace()).T
    rows=modular_pivots(mb.subs(a,2).T)
    inverse=mb[rows,:].inv()
    assert len(rows)==10 and ann.rows==14
    forms={
      'I_d1_e1':(s.Matrix([[0,1,1],[x,y,z],[1,v,0]]),z+1),
      'I_d1_e0':(s.Matrix([[0,1,1],[x,y,z],[0,1,0]]),z+1),
      'I_d0_e1_x1':(s.Matrix([[0,0,1],[1,y,z],[1,v,0]]),z+1),
      'I_d0_e1_x0':(s.Matrix([[0,0,1],[0,1,z],[1,v,0]]),z+1),
      'I_d0_e0':(s.Matrix([[0,0,1],[1,y,z],[0,1,0]]),z+1),
      'II_x1_f1':(s.Matrix([[0,x,1],[1,y,-1],[0,1,z]]),s.S.One),
      'II_x1_f0':(s.Matrix([[0,x,1],[1,y,-1],[0,0,1]]),s.S.One),
      'II_x0':(s.Matrix([[0,x,1],[0,1-x,-1],[1,0,z]]),s.S.One),
      'III_Dnonzero_a1':(s.Matrix([[1,x,0],[y,z,0],[0,0,1]]),x+z-1-y),
      'III_Dnonzero_a0':(s.Matrix([[0,1,0],[x,y,0],[0,0,1]]),1+y-x),
      'III_Dzero_k0':(s.Matrix([[x,y,0],[1-x,1-y,0],[0,0,1]]),s.S.One),
      'III_Dzero_k1':(s.Matrix([[x,y,0],[1-x,1-y,0],[0,1,1]]),s.S.One)}
    return a,u,w,F,c,top,mb,ann,rows,inverse,allowed,forms


def main():
    a,u,w,F,c,top,mb,ann,rows,inverse,allowed,forms=setup()
    x,y,z,v,q=s.symbols('x y z v q'); rr=s.symbols('r:5')
    variables=(a,x,y,z,v,*rr,q)
    P,*_=ring(variables,s.QQ)
    def canon(poly):
        out=P.zero
        for mon,co in poly.items():
            mm=(mon[0]%4,)+mon[1:]
            out[mm]=out.get(mm,s.QQ.zero)+(-1)**(mon[0]//4)*co
        out.strip_zero()
        return out
    def poly(e):
        e=s.sympify(e,locals={str(t):t for t in variables})
        try:return canon(P.from_expr(e))
        except ValueError:
            n,d=s.cancel(e).as_numer_denom()
            assert d.free_symbols <= {a}
            return canon(P.from_expr(n*s.invert(d,a**4+1,a)))
    def red(e):return poly(e).as_expr()
    # Only constant coefficients in Q[a]/(a^4+1) are inverted below.
    def cinv(e):return s.invert(e,a**4+1,a)
    charts={}; reports={}; data=json.loads(Path('certificates/square_hyperplanes33_membership.json').read_text())['charts']
    visited=[]; identity_count=0
    for name,(H,cond) in forms.items():
        L=(ann*s.Matrix(list(H*top))).jacobian(c).applyfunc(red)
        M=L; C=s.eye(10); piv=[]
        while True:
            loc=next(((i,j) for i in range(M.rows) for j in range(M.cols)
                      if M[i,j]!=0 and M[i,j].free_symbols <= {a}),None)
            if loc is None:break
            i,j=loc; val=M[i,j]; iv=cinv(val); assert red(val*iv)==1
            rrows=[k for k in range(M.rows) if k!=i]; ccols=[k for k in range(M.cols) if k!=j]
            C=(C[:,ccols]-C[:,j]*M[i,ccols]*iv).applyfunc(red)
            M=(M[rrows,ccols]-M[rrows,j]*M[i,ccols]*iv).applyfunc(red);piv.append(str(val))
        charts[name]=(H,cond,L,M,C)
        reports[name]={'residual_shape':list(M.shape),'constant_pivots':piv}
        if M.cols==0:continue
        cv=C*s.Matrix(rr[:M.cols]); topc=top.subs(dict(zip(c,cv)))
        rhs=s.Matrix(list(H*topc)); bc=(inverse*rhs[rows,:]).applyfunc(red)
        opens=[cv[k] for k in [0,1,3]]+[bc[k] for k in [0,1,3]]
        # These six coefficients are exactly the obstruction to the free X,S quotient.
        vals={u[2*j]:[0,0,cv[0],cv[1],0,cv[2],cv[3],cv[4]][j] for j in range(8)}
        vals.update({u[2*j+1]:[0,0,cv[5],cv[6],0,cv[7],cv[8],cv[9]][j] for j in range(8)})
        vals.update({u[16+j]:0 for j in range(16)})
        vals.update({u[16+j]:bc[k] for k,j in enumerate(allowed)})
        # Sufficiency of vanishing is checked on the universal independent coefficients below.
        for j in range(M.cols):
            key=name+'_'+str(j)
            if key in ['I_d1_e1_0','I_d1_e1_1']:continue
            visited.append(key); rec=data[key]
            sub={rr[k]:0 for k in range(j)}|{rr[j]:1}
            sources=list((M*s.Matrix(rr[:M.cols])).subs(sub))+[1-q*H.det()*cond]
            expected_open=[poly(e.subs(sub)) for e in opens]
            assert len(rec['source'])==len(sources),(key,len(rec['source']),len(sources),M.shape)
            src=[poly(rec['source'][str(k+1)]) for k in range(len(sources))]
            assert src==[poly(e) for e in sources]
            got_open=[poly(rec['open'].get(str(k+1),'0')) for k in range(6)]
            assert got_open==expected_open
            claims={int(k):poly(e) for k,e in rec['claims'].items()}
            expected={
              'II_x1_f0_0':[rr[1],rr[2],rr[3],y,x+a*a],
              'III_Dnonzero_a0_0':[rr[1],rr[2],rr[3],y,x-a*a],
              'III_Dnonzero_a0_1':[rr[2],rr[3],y,x*x+a*a]}.get(key,[s.S.One])
            assert list(claims.values())==[poly(e) for e in expected]
            targets={t[0]:t[1:] for t in rec['targets']}
            assert {(i,j) for i,j,n in targets.values()}=={(i,j+1) for i in claims for j,e in enumerate(got_open) if e}
            accum={k:P.zero for k in targets}
            for row,col,co in rec['coefficients']:accum[col]+=poly(co)*src[row-1]
            for col,(i,j,n) in targets.items():
                assert 0<=n<=16
                assert canon(accum[col]-claims[i]*got_open[j-1]**n)==P.zero,(key,col)
                identity_count+=1
    assert set(visited)==set(data)
    # Universal free quotient: no relation survives on span(X,S) when the six coefficients vanish.
    b=s.symbols('b:10'); cv=s.Matrix(c); vals={u[2*j]:[0,0,c[0],c[1],0,c[2],c[3],c[4]][j] for j in range(8)}
    vals.update({u[2*j+1]:[0,0,c[5],c[6],0,c[7],c[8],c[9]][j] for j in range(8)})
    vals.update({u[16+j]:0 for j in range(16)});vals.update({u[16+j]:b[k] for k,j in enumerate(allowed)})
    free=F.subs(vals)[[0,2,8,10],:].subs({c[k]:0 for k in [0,1,3]}|{b[k]:0 for k in [0,1,3]})
    assert free==s.zeros(4,16)
    # Largest chart: S=r1+r2 is a unit, x=z, y=z+a^2 z^2.
    H,cond,L,M,C=charts['I_d1_e1']; r1,r2,r3=rr[1:4]
    eq=M*s.Matrix([1,r1,r2,r3]); S=r1+r2
    for rv,unit in [(s.Matrix([1,r1,r2,r3]),r1+r2),(s.Matrix([0,1,r2,r3]),1+r2)]:
        cc=C*rv; rhs=s.Matrix(list(H*top.subs(dict(zip(c,cc))))); bb=(inverse*rhs[rows,:]).applyfunc(red)
        op=[cc[k] for k in [0,1,3]]+[bb[k] for k in [0,1,3]]
        assert red(op[0]-a*a*unit)==0
        op[-1]=red(op[-1]-a*(M*rv)[4])
        assert all(s.Poly(red(e),r1,r2).rem(s.Poly(unit,r1,r2)).is_zero for e in op)
    assert red(eq[2]-a*a*(z-x))==0
    assert red(eq[1]-(a*a*x*z-y+z)*S)==0
    assert red(eq[6]-a*a*r1*(v+a*a))==0
    K=s.QQ.alg_field_from_poly(s.Poly(a**4+1,a),alias='aa')
    def gb(es,vs):
        R,*_=ring(vs,K,order='grevlex')
        def convert(e):return R.from_dict({mon:K.new([s.QQ.from_sympy(co) for co in s.Poly(val,a).all_coeffs()]) for mon,val in s.Poly(red(e),*vs).terms()})
        G=groebner([convert(e) for e in es if e!=0],R)
        return G,convert
    roots={x:z,y:z+a*a*z*z}
    for branch in [{r1:0},{v:-a*a}]:
        sub=roots|branch; es=[red(e.subs(sub)) for e in eq]
        nz=red((H.det()*cond*S).subs(sub)); es.append(1-q*nz)
        vs=tuple(sorted(set().union(*(e.free_symbols for e in es))-{a},key=str));G,convert=gb(es,vs)
        if v in branch:assert len(G)==1 and G[0]==G[0].ring.one
        else:
            expected=[z*z+a*a,r2-a*a*(1-z),r3-1+(1+a*a)*z,v+1]
            assert all(convert(e).rem(G)==0 for e in expected)
    # Adjacent projective chart: v=-a^2, x=a^2, y=0, r2=r3=0.
    eq1=M*s.Matrix([0,1,r2,r3]);S1=1+r2
    assert red(eq1[6]-a*a*(v+a*a))==0
    assert red(eq1[1]-(a*a*x*z-y+z)*S1)==0
    assert red(eq1[0]+a*x*(a*a*x+1)*S1)==0
    assert red(H.det().subs({v:-a*a,y:z+a*a*x*z})+a*a*x*(1+z))==0
    es=[red(e.subs({v:-a*a,x:a*a,y:0})) for e in eq1]
    G,convert=gb(es+[1-q*(z+1)],(z,r2,r3,q));assert convert(r2).rem(G)==0 and convert(r3).rem(G)==0
    # All three remaining non-E boundary cases have rank(top)<=2.
    invalid=[('I_d1_e1',{x:a*a,y:0,v:-a*a},[0,1,0,0]),
             ('II_x1_f0',{x:-a*a,y:0},[1,0,0,0]),
             ('III_Dnonzero_a0',{x:a*a,y:0},[1,0,0,0])]
    for name,hs,rv in invalid:
        cv=(charts[name][4].subs(hs)*s.Matrix(rv)).applyfunc(red)
        assert top.subs(dict(zip(c,cv)))[2,:].applyfunc(red)==s.zeros(1,8)
    def restore(name,hs,rv):
        H,cond,L,M,C=charts[name];cv=(C.subs(hs)*s.Matrix(rv)).applyfunc(red)
        assert (L.subs(hs)*cv).applyfunc(red)==s.zeros(14,1)
        tc=top.subs(dict(zip(c,cv))).applyfunc(red);rhs=s.Matrix(list(H.subs(hs)*tc))
        bc=(inverse*rhs[rows,:]).applyfunc(red)
        assert (mb*bc-rhs).applyfunc(red)==s.zeros(24,1)
        vals={u[2*j]:[0,0,cv[0],cv[1],0,cv[2],cv[3],cv[4]][j] for j in range(8)}
        vals.update({u[2*j+1]:[0,0,cv[5],cv[6],0,cv[7],cv[8],cv[9]][j] for j in range(8)})
        vals.update({u[16+j]:0 for j in range(16)});vals.update({u[16+j]:bc[k] for k,j in enumerate(allowed)})
        return F.subs(vals).applyfunc(red)
    growth=[]; isomorphisms=[]
    for sg in [1,-1]:
        zz=sg*a**3
        R=restore('I_d1_e1',{x:zz,y:zz+1,z:zz,v:-1},[1,0,a*a*(1-zz),1-(1+a*a)*zz])
        dims,_=exact_hilbert(R,a,4);assert dims==[1,4,10,20,36];growth.append(dims)
        R=restore('III_Dnonzero_a0',{x:sg*a**3,y:0},[0,1,0,0])
        # Explicit six-row basis, checked against every original relation column.
        Q=s.zeros(16,6);pivot=[1,2,3,4,5,9]
        for j,k in enumerate(pivot):Q[k,j]=1
        Q[14,0]=sg*a**3;Q[8,1]=sg*a*a;Q[6,2]=sg*a
        Q[11,3]=1;Q[15,4]=1;Q[12,5]=-a*a
        assert (R-Q*R[pivot,:]).applyfunc(red)==s.zeros(16,16)
        cols=modular_pivots(R.subs(a,2))
        assert len(cols)==6 and red(R[pivot,cols].det())!=0
        # Fixed i may be either a^2 or -a^2; both conventions are matched.
        for sign_i in [1,-1]:
            old_a=sg*sign_i*a; ii=sign_i*a*a
            rules=old_rules(old_a,ii,1,0,0,-1/old_a)
            rules={k:{pair:red(s.sympify(co).subs(s.I,ii)) for pair,co in row.items()} for k,row in rules.items()}
            P0=permutation_matrix(sign_i)
            if sg*sign_i==-1:P0=s.eye(4)[[2,3,0,1],:]*P0
            E=(s.kronecker_product(P0,P0)*relation_space(rules)).applyfunc(red)
            # Determine a diagonal scale of S; four elementary possibilities suffice.
            found=[]
            for scale in [s.S.One,-s.S.One,a,-a,a*a,-a*a,a**3,-a**3]:
                D=s.diag(1,1,scale,1);actual=s.kronecker_product(D,D)*E
                if (actual-Q*actual[pivot,:]).applyfunc(red)==s.zeros(16,6):found.append(str(scale))
            assert found,(sg,sign_i)
            isomorphisms.append({'epsilon':sg,'sigma':sign_i,'E_parameter':str(old_a),'scale_S':found[0]})
    result={'status':'PASS','normal_forms':12,'projective_charts':33,'membership_identities':identity_count,
            'open_chart_growth':growth,'E_isomorphisms':isomorphisms,'result':'Exactly the known E family at a^4=-1; independent audit pending.',
            'charts':reports}
    Path('certificates/square_hyperplanes33_certificate.json').write_text(json.dumps(result,indent=2)+'\n')
    print('PASS: two square hyperplanes; 12 normal forms, 33 projective charts, exact identities, E identification.')

if __name__=='__main__':main()
