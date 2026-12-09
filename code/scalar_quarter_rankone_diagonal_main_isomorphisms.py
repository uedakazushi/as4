"""Exact full main-chart tensor actions and all automorphism enhancements."""
import sympy as s
from scalar_quarter_fixed_projection_kernel import Y,PAIRS
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from apolar_native_quadratic_filtration import Matrix

def certify_isomorphisms(D):
    K=D['K'];u,A,B,tau=D['u'],D['A'],D['B'],D['tau'];Delta=D['Delta'];a,b,c,d=Y;source=s.Matrix.hstack(*[tensor_quad(Q) for Q in [a*a,b*b,a*c-a*d,a*c-b*c,tau*a*c-b*d,c*d]],*[s.I*Q for Q in WEDGES]);J=s.Matrix([[0,tau,0,0],[1,0,0,0],[0,0,0,tau],[0,0,1,0]]);Inv=s.Matrix([[0,1,0,0],[1,0,0,0],[0,0,1,0],[0,0,0,tau]]);free=[1,2,3,4,10,11,13,14,20,30,31,38];report=[];actions={}
    for name,G,target in [('J',J,source),('inv',Inv,source.subs(u,1/tau-1))]:
     rr=list(target.T.rref()[1]);image=s.kronecker_product(G,G)*source;HH=(target[rr,:].inv()*image[rr,:]).applyfunc(s.cancel);assert (image-target*HH).applyfunc(s.cancel)==s.zeros(16,12);H=Matrix([[K(co) for co in row] for row in HH.tolist()],12,K);C=H*D['CM']*H.transpose();new=[C.data[PAIRS[j][0]][PAIRS[j][1]] for j in free]
     av=new[0]/new[5];bv=new[1]/new[5];actions[name]=(av,bv);tv=K(tau if name=='J' else 1/tau);dv=-(av*(bv+1)+bv*(tv*tv+tv+1)+tv*tv)/(tv**3+tv*(av+bv)-av*bv)
     assert new[2]==tv*new[5] and new[6]/new[5]==dv and new[10]/new[11]==bv
     assert all(not new[j] for j in [3,4,7,8,9]);expectedA=K(tau*tau*(A*B+A-B*tau+tau*tau))/K(Delta) if name=='J' else -K(A*(B+1)+B*(tau*tau+tau+1)+tau*tau)/K(tau*Delta);expectedB=K(tau*tau/B) if name=='J' else K(B/(tau*tau));assert av==expectedA and bv==expectedB
     out={'action':name,'Anew':str(s.factor(K.to_sympy(av))),'Bnew':str(s.factor(K.to_sympy(bv))),'Cnew':str(s.factor(K.to_sympy(new[5]))),'Fnew':str(s.factor(K.to_sympy(new[11])))};report.append(out);print('MAIN_FULL_ACTION',out,flush=True)

    def evaluate(co,images):
     def poly(pp):
      return sum((K(s.Rational(int(cc.numerator),int(cc.denominator)))*sprod(images,mon) for mon,cc in pp.to_dict().items()),K.zero)
     def sprod(images,mon):
      value=K.one
      for im,ex in zip(images,mon):value*=im**ex
      return value
     return (poly(co.real)+K(s.I)*poly(co.imag))/poly(co.den)
    jA,jB=actions['J'];iA,iB=actions['inv'];jimages=(K(u),jA,jB);iimages=(K(1/tau-1),iA,iB)
    assert evaluate(jA,jimages)==K(A) and evaluate(jB,jimages)==K(B)
    assert evaluate(iA,iimages)==K(A) and evaluate(iB,iimages)==K(B)
    assert evaluate(jA,iimages)==evaluate(iA,jimages) and evaluate(jB,iimages)==evaluate(iB,jimages)
    for name,(av,bv) in actions.items():
     tv=K(tau if name=='J' else 1/tau);dp=tv**3+tv*(av+bv)-av*bv;hp=av*bv+av+bv+tv*tv;ap=av+tv*tv
     expected=[K(tau**4*(tau+1)**2/Delta),K(tau**3*(tau+1)*(A*B+A+B+tau*tau)/(B*Delta)),K(tau*tau*(tau+1)*(A+tau*tau)/Delta)] if name=='J' else [K(B*B*(tau+1)**2/(tau**3*Delta)),-K(B*(tau+1)*(A*B+A+B+tau*tau)/(tau**3*Delta)),-K(B*(tau+1)*(A+tau*tau)/(tau*tau*Delta))]
     assert [dp,hp,ap]==expected
    assert jA-K(A)==K((tau-A)*(tau-B)*(A+tau*tau)/Delta)
    # Fixed J requires B=+/-tau. The minus case forces A=tau and H=0, excluded.
    assert s.expand((A*B+A+B+tau*tau).subs({A:tau,B:-tau},simultaneous=True))==0
    Fsign=s.diag(1,1,-1,-1);M=s.diag(1,1,s.I,s.I)*J;assert (M*M-tau*Fsign).applyfunc(s.expand)==s.zeros(4)
    rr=list(source.T.rref()[1]);image=s.kronecker_product(M,M)*source;HH=(source[rr,:].inv()*image[rr,:]).applyfunc(s.cancel);HM=Matrix([[K(co) for co in row] for row in HH.tolist()],12,K);sub=Matrix([[evaluate(co,(K(u),K(A),K(tau))) for co in row] for row in D['CM'].data],12,K);assert (HM*sub*HM.transpose()).equals(Matrix([[K(s.I*tau*tau)*co for co in row] for row in sub.data],12,K))
    return {'scope':'Full isomorphisms/Aut within the stated D0 main open chart;notwholeD0coverage','generators':report,'group':'Commuting involutions J andinv,allfourorbits;bothpreservetheentiredeclaredopen.','full_Aut':'B!=tau:Gm×C2(two components);B=tau:Gm×C4(four components),allAallowed. Scalar/Fsign plusM=diag(1,1,i,i)J_tau onB=tau,M²=tauFsign.','fixed_locus_argument':'J:Bnew=tau²/B;Anew-A=(tau-A)(tau-B)(A+tau²)/Delta. MinusB=-tau forcesA=tau,H=0,excluded;thereforeonlyB=tau. Noinvautomorphismastau²!=1.'}
