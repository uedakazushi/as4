"""Actual phase Mobius graph, parent conic cofactor necessity, and a Hensel witness.
No inverse of an unknown minor or parent-dependent conjugate norm is used.
"""
import itertools,math,signal,time
from flint import fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,finish
from first_I_diagonal_qplus_closed_H_original_parent_arithmetic import make_closed
INPUT='research_inputs/first_I_diagonal_qplus_closed_H_phase_conic_cofactor_original_parent_explicit_prime_Jacobian_strict_support_point.json.gz'

def actual_reference_phase_graph(previous244):
    st=time.monotonic();signal.alarm(120);c=make_closed();a=c.a;n,s,r,l,k=a.C.gens();src=previous244['fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference'];D=s-r;D0=s-r*r;S=s+1;N1=n*s*r-s*s-s*r-r*r;M=n*r-r*r-r-1;lg=a.norm(-D*D0,s*r);E=a.norm(D*N1,s);q=a.norm(-8*s*D*N1,S);Q0=a.bound(8*(s-1)*(D*N1-2*s*(s*M-D*D0)));Q1=a.bound(-8*s*s*(r-1)*M-Q0)
    def sub(P):
     ans=a.Z
     for j in range(max(0,int(P.degrees()[3])),-1,-1):ans=c.add(c.mul(ans,lg),a.poly(coefficient(a,P,3,j)))
     return ans
    O={tuple(mo):a.decode(F)for mo,F in zip(src['actual_reference_difference_phase_monomials'],src['actual_reference_difference_coefficients'])};closed={}
    for mo,F in O.items():
     NN,DD=sub(F[0]),sub(F[1]);assert c.unit(DD[0]);closed[mo]=c.mul(NN,c.inv(DD))
    assert not c.sub(sub(a.bound(fmpq_mpoly(src['actual_E'],a.C))),E)[0]
    FX={(1,0):a.poly(r/2),(0,1):a.poly(-S/2),(0,0):a.norm(r*(s*s-1),2*s)};FB={(0,1):a.poly(S)}
    def mul(P,Q):
     out={}
     for mo,F in P.items():
      for mm,G in Q.items():
       loc=tuple(x+y for x,y in zip(mo,mm));out[loc]=c.add(out.get(loc,a.Z),c.mul(F,G))
     return{mo:F for mo,F in out.items()if F[0]}
    out={}
    for mo,F in closed.items():
     ex,ey,eb=mo;assert not ey;P={(0,0):F}
     for _ in range(ex):P=mul(P,FX)
     for _ in range(eb):P=mul(P,FB)
     for loc,V in P.items():out[loc]=c.add(out.get(loc,a.Z),V)
    out={mo:F for mo,F in out.items()if F[0]};target={(1,1):q,(1,0):a.neg(q),(0,1):a.poly(Q1),(0,0):a.poly(Q0)};scale=c.mul(c.mul(a.poly((k-1)*S*r/2),E),c.inv(q));assert c.unit(scale[0])and c.unit(scale[1]);refs=0;inp=sum(len(F[0].to_dict())+len(F[1].to_dict())for F in list(closed.values())+list(out.values())+list(target.values())+[scale])
    for mo in sorted(set(out)|set(target)):
     V=a.mul(scale,target.get(mo,a.Z));refs+=len(V[0].to_dict())+len(V[1].to_dict());assert refs+inp<=100000;assert not c.sub(c.norm(V),out.get(mo,a.Z))[0],('REFERENCE_T_B_GRAPH_BACKMAP',mo)
    a.unit(q[0]);a.unit(q[1]);assert refs+inp+len(Q0.to_dict())+len(Q1.to_dict())<=100000
    result=finish(a,st,{'status':'ACTUAL_ADOPTED244_REFERENCE_FIVE_COEFFICIENTS_H0_AND_TRUE_T_B_MOBIUS_GRAPH_FULL_NATIVE_BACKMAP_PASS','actual_original_reference_difference_source':[[list(mo),a.encode(F)]for mo,F in O.items()],'actual_closed_H_graph_ell':a.encode(lg),'actual_T_B_X_graph':[[list(mo),a.encode(F)]for mo,F in FX.items()],'actual_T_B_original_b_graph':[[list(mo),a.encode(F)]for mo,F in FB.items()],'actual_transformed_original_reference_coefficients':[[list(mo),a.encode(F)]for mo,F in sorted(out.items())],'actual_known_parent_AS_unit_graph_scale':a.encode(scale),'actual_known_parent_AS_unit_q':a.encode(q),'actual_graph_q_times_c0':str(Q0),'actual_graph_q_times_c1':str(Q1),'actual_graph_coefficients_T_B':[[list(mo),a.encode(F)]for mo,F in sorted(target.items())],'actual_full_unreduced_reference_terms':refs,'actual_source_weight_target_input_terms':inp})
    return result

def parent_phase_conic_scalar(previous253,previous252,previous249,graph):
    st=time.monotonic();signal.alarm(120);c=make_closed();a=c.a;n,s,r,l,k=a.C.gens();previous=previous253;matrix=previous['fresh_append_fifth_original_parent_row_same_known_column_units_all3_backmaps'];R=[[a.decode(F)for F in row]for row in matrix['actual_primitive_five_by_three_original_parent_matrix']];old=previous252['fresh_genuine_original_parent_four_necessary_rows_all12_full_positive_unit_backmaps'];C=[a.bound(fmpq_mpoly(F,a.C))for F in old['actual_known_parent_unit_column_scales']];S=s+1;D=s-r;D0=s-r*r;N1=n*s*r-s*s-s*r-r*r;M=n*r-r*r-r-1;E=a.norm(D*N1,s);Tg=a.norm(s*M-D*D0,s);p=s-1;q=a.norm(-8*s*D*N1,S);Q0=a.bound(8*p*(D*N1-2*s*(s*M-D*D0)));Q1=a.bound(-8*s*s*(r-1)*M-Q0)
    assert str(Q0)==graph['actual_graph_q_times_c0']and str(Q1)==graph['actual_graph_q_times_c1']and a.encode(q)==graph['actual_known_parent_AS_unit_q']
    zold=arithmetic(('m','x','y','w','k'));om,ox,oy,ow,ok=zold.C.gens();uu=previous249['fresh_three_literal_positive_parent_rows_all27_original_phase_backmaps']['actual_literal_known_parent_unit_column_scales'];assert zold.bound(fmpq_mpoly(uu[1],zold.C))==zold.o and zold.bound(fmpq_mpoly(uu[2],zold.C))==zold.o and zold.bound(fmpq_mpoly(uu[6],zold.C))==(ox-oy)*(ox*ox-oy)
    assert C[0]==a.bound(p*(r-1)**3)and C[1]==(r-1)**3 and C[2]==a.bound(N1*(r+1)**4*S*S)
    U6g=a.norm(-8*s*(r-1)**3*D,(r+1)**4*S**3);xg=a.norm((r-1)*(s-1),(r+1)*S);yg=a.norm((r-1)**2,(r+1)**2);assert not c.sub(c.mul(c.sub(xg,yg),c.sub(c.mul(xg,xg),yg)),U6g)[0];assert not c.sub(c.mul(a.poly(C[2]),U6g),c.mul(a.poly((r-1)**3),q))[0]
    A0=c.mul(a.poly(r*(s-1)*S*S),Tg);lg=a.norm(-D*D0,s*r);A1=c.mul(a.poly(S/2),c.sub(c.mul(a.poly(r*r+2*r-(2*r+1)*s),Tg),c.mul(a.poly(r*(r*r-1)),lg)));c0=c.sub(c.mul(c.mul(a.poly(2*a.o),A0),c.inv(c.mul(E,a.poly(S*r)))),a.norm(s*s-1,s));c1=c.add(c.add(c.mul(c.mul(a.poly(2*a.o),A1),c.inv(c.mul(E,a.poly(r)))),a.norm(s*s-1,s)),a.norm(S,r));assert not c.sub(c.mul(q,c0),a.poly(Q0))[0]and not c.sub(c.mul(q,c1),a.poly(Q1))[0]
    print('PASS_ORIGINAL_PARENT_KNOWN_UNIT_KERNEL_SCALES_AND_PHASE_T_MOBIUS_GRAPH_COEFFICIENTS',a.products,a.maxbits,time.monotonic()-st,flush=True)
    refs=0;inp=sum(len(F[0].to_dict())+len(F[1].to_dict())for row in R for F in row)+sum(len(F.to_dict())for F in[Q0,Q1,p]);cross=[];rec=[]
    for j1,j2 in[(1,2),(2,0),(0,1)]:
     V=a.mul(R[0][j1],R[1][j2]);W=a.mul(R[0][j2],R[1][j1]);refs+=sum(len(P.to_dict())for P in V+W);assert refs+inp<=100000;Z=c.sub(c.norm(V),c.norm(W));assert Z[1]==a.o;cross.append(Z);rec.append({'actual_column_pair':[j1,j2],'actual_full_unreduced_positive_product':a.encode(V),'actual_full_unreduced_negative_product':a.encode(W),'actual_cross_component':a.encode(Z)})
    Z,scale=c.normalize(cross,[a.O]);assert all(F[1]==a.o for F in Z);z0,z1,z2=[F[0]for F in Z];print('PARENT_COFACTOR_PRIMITIVE_VECTOR',[(len(z.to_dict()),z.degrees())for z in[z0,z1,z2]],'REFS',refs,a.products,a.maxbits,time.monotonic()-st,flush=True)
    L=a.bound(a.pmul(p,z1)-z0);T1=a.pmul(a.pmul(p,L),z2);T2=a.pmul(a.pmul(Q1,a.pmul(p,z1)),z0);T3=a.pmul(a.pmul(Q0,z0),z0);refs+=sum(len(P.to_dict())for P in[T1,T2,T3]);F=c.red(a.bound(T1+T2+T3));assert refs+inp+sum(len(P.to_dict())for P in[z0,z1,z2,L,T1,T2,T3,F])<=100000;primitive=F;U=a.o
    for G in c.actual_parent_monic_factors:
     while primitive and any(mo[j]for mo in primitive.to_dict()for j in range(4)):
      Q,rem=divmod(primitive,G);a.bound(Q);a.bound(rem)
      if c.red(rem):break
      Q=c.red(Q);prod=a.pmul(Q,G);refs+=len(prod.to_dict());assert refs+inp<=100000;assert not c.red(prod-primitive);primitive=Q;U=a.pmul(U,G)
    a.unit(U);assert not c.red(a.pmul(primitive,U)-F);assert refs+inp+sum(len(P.to_dict())for P in[z0,z1,z2,F,primitive,U])<=100000
    out=finish(a,st,{'status':'ORIGINAL_PARENT_PHASE_CONIC_COFACTOR_QUARTIC_FULL_NATIVE_NECESSARY_SCALAR_COMPLETE','actual_preserved_parent_kernel_unit_column_scales':list(map(str,C)),'actual_reduced_known_unit_kernel_weights':['s-1','1',a.encode(q)],'actual_phase_T_graph_q_times_c0':str(Q0),'actual_phase_T_graph_q_times_c1':str(Q1),'actual_original_parent_cross_product_records':rec,'actual_known_unit_normalized_cross_vector':list(map(a.encode,Z)),'actual_known_unit_cross_normalization_scale':a.encode(scale[0]),'actual_full_unreduced_conic_three_terms':list(map(str,[T1,T2,T3])),'actual_full_native_parent_phase_conic_necessary_scalar':str(F),'actual_removed_known_parent_AS_unit':str(U),'actual_primitive_necessary_parent_scalar':str(primitive),'actual_all_unreduced_reference_terms':refs,'actual_input_terms':inp})
    return out

def fixed_prime_Hensel_strictness_point(previous253,scalar,fixed):
    st=time.monotonic();signal.alarm(120);c=make_closed();a=c.a;n,s,r,l,k=a.C.gens();p=int(fixed['actual_prime']);point=list(map(int,fixed['actual_original_n_s_r_ell_k_point']));assert p==65537 and all(p%d for d in range(2,math.isqrt(p)+1));assert len(point)==5 and all(0<=v<p for v in point)
    P=[a.bound(fmpq_mpoly(text,a.C))for text in previous253['fresh_five_parent_scalar_and_known_unit_primitive_n_leading_source']['actual_five_original_parent_scalar_sources']];R=[[a.decode(F)for F in row]for row in previous253['fresh_append_fifth_original_parent_row_same_known_column_units_all3_backmaps']['actual_primitive_five_by_three_original_parent_matrix']];Omega=a.bound(fmpq_mpoly(scalar['actual_primitive_necessary_parent_scalar'],a.C));stats={'actual_monomial_evaluations':0,'residue_product_upper_bound':0}
    def ev(F,derivative=None):
        F=a.bound(F);ans=0
        for mo,v in F.to_dict().items():
            ex=list(map(int,mo));z=int(v.numerator)*pow(int(v.denominator),-1,p)%p
            if derivative is not None:
                if not ex[derivative]:continue
                z=z*ex[derivative]%p;ex[derivative]-=1;stats['residue_product_upper_bound']+=1
            stats['actual_monomial_evaluations']+=1
            for i,e in enumerate(ex):
                if e:z=z*pow(point[i],e,p)%p;stats['residue_product_upper_bound']+=2*e.bit_length()+1
            ans=(ans+z)%p;assert stats['residue_product_upper_bound']<=1000000
        return ans
    def determinant(MM):
        ans=0
        for t in itertools.permutations(range(len(MM))):
            sign=(-1)**sum(t[i]>t[j]for i in range(len(t))for j in range(i+1,len(t)));v=sign
            for i,j in enumerate(t):v=v*MM[i][j]%p;stats['residue_product_upper_bound']+=1
            ans=(ans+v)%p
        return ans
    f=k*k+2*k-1;H=(s-r)*(s-r*r)+s*r*l;assert ev(f)==0 and ev(H)==0;fp=(2*point[4]+2)%p;assert fp
    vals=[ev(F)for F in P];assert vals==[0]*5;J=[[ev(F,j)for j in[0,1,2]]for F in P[:3]];jd=determinant(J);assert jd;J4=jd*fp%p;assert J4
    rr=[[ev(F[0])*pow(ev(F[1]),-1,p)%p for F in row]for row in R[:2]];cross=[(rr[0][i]*rr[1][j]-rr[0][j]*rr[1][i])%p for i,j in[(1,2),(2,0),(0,1)]];assert any(cross);omega=ev(Omega);assert omega
    Jparent=r*n*n+((r+1)*l-r*r-4*r-1)*n+l*l-3*(r+1)*l+3*(r*r+r+1);gates=list(a.units)+[l,Jparent,r*r+r+1,r*r-r+1];gv=[ev(F)for F in gates];assert all(gv);inp=sum(len(F.to_dict())for F in P+[Omega,f,H]+gates)+sum(len(F[0].to_dict())+len(F[1].to_dict())for row in R for F in row);assert inp<=100000 and stats['residue_product_upper_bound']<=1000000
    return finish(a,st,{'actual_prime':p,'actual_original_n_s_r_ell_k_point':point,'actual_five_old_scalar_residues':vals,'actual_first_three_scalar_n_s_r_Jacobian_matrix':J,'actual_first_three_scalar_n_s_r_Jacobian_determinant':jd,'actual_k_minpoly_derivative':fp,'actual_full_four_variable_Hensel_Jacobian_determinant':J4,'actual_original_row01_matrix_residues':rr,'actual_original_row01_cross_residues':cross,'actual_new_primitive_phase_conic_scalar_residue':omega,'actual_known_parent_gate_polynomials':list(map(str,gates)),'actual_known_parent_gate_residues':gv,'actual_input_terms':inp,**stats,'all_fixed_prime_residues_and_invertible_Hensel_Jacobian_exact':True,'strictness_uses_char_zero_Hensel_lift_and_rank_two_minor_identity_not_finite_field_membership':True,'witness_is_only_an_old_necessary_parent_upper_bound_point_not_an_AS_example':True})
