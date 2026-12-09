"""All-closed qplus/r1/h=0 exclusion and the h-unit original cubic chart.

Every source comes from a fresh full revision-231 replay. Large rejected
function-field coefficients, modular searches and linear solvers are not used
by this fixed helper. No unknown leading minor or norm is inverted.
"""
import itertools,signal,time
from flint import fmpq_mpoly
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import primitive,finish
INPUT='research_inputs/first_I_diagonal_qplus_closed_r_one_h_zero_nine_original_scalar_positive_QQ_weights_unit_target.json.gz'

def determinant(c,M):
 a=c.a;D={0:a.o};width=len(M)
 for row in M:
  E={}
  for mask,V in D.items():
   for j in range(width):
    if(mask>>j)&1 or not row[j]:continue
    sign=(-1)**((mask>>(j+1)).bit_count()%2);key=mask|(1<<j);term=c.red(a.pmul(V,row[j]));E[key]=a.bound(E.get(key,a.z)+sign*term)
  D=E
 return D.get((1<<width)-1,a.z)

def positive_adjugate_row(c,M,column):
 a=c.a;weights=[]
 for i in range(len(M)):
  minor=[[P for j,P in enumerate(row)if j!=column]for h,row in enumerate(M)if h!=i];weights.append(a.bound((-1)**(i+column)*determinant(c,minor)))
 det=determinant(c,M)
 for j in range(len(M)):assert c.red(sum((a.pmul(weights[i],M[i][j])for i in range(len(M))),a.z))==(det if j==column else a.z)
 return det,weights

def known_unit_content(a,P):
 full=P;U=a.o
 for factor in a.units:
  while P and not P.is_constant()and not P%factor:P=a.bound(P//factor);U=a.pmul(U,factor)
 a.unit(U);assert a.pmul(P,U)==full;return P,U

def nine_original_scalar_sources(previous,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();a.units.append((s-1)**2+s*l);h=previous['fresh_r_one_known_unit_source_and_true_h_zero_phase_maps'];R=[]
 for row in h['actual_h_zero_necessary_frame']:
  decoded=[a.decode(F)for F in row];assert all(F[1]==a.o for F in decoded);R.append([F[0]for F in decoded])
 old=previous['fresh_binary_positive_adjugate_determinants_and_global_monic_n_cubic'];B=[[a.bound(fmpq_mpoly(t,a.C))for t in row]for row in old['actual_four_binary_original_necessary_coefficient_rows']];oldD=[a.bound(fmpq_mpoly(rec['actual_primitive_n_cubic_necessary'],a.C))for rec in old['actual_three_positive_binary_adjugate_determinant_necessary_polynomials']];newD=[];newrecords=[]
 def mul(P,Q):return c.red(a.pmul(P,Q))
 def leading_minor(i,j):return a.bound(mul(R[i][3],R[j][1])-mul(R[j][3],R[i][1]))
 for j in[6,8,10]:
  rows=[1,4,j];weights=[leading_minor(4,j),-leading_minor(1,j),leading_minor(1,4)];out=[c.red(sum((a.pmul(W,R[i][col])for W,i in zip(weights,rows)),a.z))for col in range(5)];assert not out[1]and not out[3];rr,scale=c.normalize([a.poly(out[col])for col in[0,2,4]],[a.O]);assert all(F[1]==a.o for F in rr);binary=[F[0]for F in rr];full,adj=positive_adjugate_row(c,[B[0],B[1],binary],0);P,U=known_unit_content(a,full);newD.append(P);newrecords.append({'actual_original_Q_rows':rows,'actual_full_leading_Y_three_row_syzygy_weights':list(map(str,weights)),'both_actual_leading_Y_columns_canceled_exact':True,'actual_known_unit_binary_scale':a.encode(scale[0]),'actual_new_binary_necessary_coefficients_b2_x0b_x02':list(map(str,binary)),'actual_full_three_binary_determinant':str(full),'actual_positive_binary_adjugate_first_row':list(map(str,adj)),'actual_removed_known_AS_unit_content':str(U),'actual_primitive_scalar_necessary':str(P)})
 res=[];rrecords=[]
 for j in[1,2,3]:
  C0,B0,A0=B[0];F,E,D=B[j];M=[[A0,B0,C0,a.z],[a.z,A0,B0,C0],[D,E,F,a.z],[a.z,D,E,F]];full,adj=positive_adjugate_row(c,M,3);u=a.bound(mul(A0,F)-mul(C0,D));v=a.bound(mul(A0,E)-mul(B0,D));w=a.bound(mul(B0,F)-mul(C0,E));assert full==a.bound(mul(u,u)-mul(v,w));P,U=known_unit_content(a,full);res.append(P);rrecords.append({'actual_original_binary_rows':[0,j],'actual_full_X_quadratic_Sylvester_matrix':[[str(P)for P in row]for row in M],'actual_full_X_quadratic_resultant':str(full),'actual_positive_Sylvester_adjugate_last_row':list(map(str,adj)),'all4_positive_adjugate_coefficients_backchecked':True,'actual_removed_known_AS_unit_content':str(U),'actual_primitive_scalar_necessary':str(P)})
 scalars=oldD+newD+res;assert list(map(str,scalars))==fixed['expected_nine_original_field_scalar_necessary_polynomials'];prim=[];numeric=[]
 for P in scalars:
  Q=primitive(a,P);U=a.bound(P//Q);assert U.is_constant()and U and a.pmul(Q,U)==P;prim.append(Q);numeric.append(str(U))
 assert list(map(str,prim))==fixed['expected_primitive_field_scalar_necessary_polynomials'];assert numeric==fixed['expected_removed_numeric_unit_contents']
 return finish(a,st,{'actual_old_three_n_cubic_scalar_necessary_polynomials':list(map(str,oldD)),'actual_three_new_Y_leading_syzygy_binary_adjugate_scalar_records':newrecords,'actual_three_original_binary_X_Sylvester_positive_scalar_records':rrecords,'actual_all_nine_original_field_scalar_necessary_polynomials':list(map(str,scalars)),'actual_removed_nine_numeric_units':numeric,'actual_primitive_nine_field_scalar_necessary_polynomials':list(map(str,prim)),'all_nine_are_actual_original_AS_necessary_on_qplus_r1_h0':True,'logical_bridge':'Fresh231alreadyprovesHunitONh0 andoldthreebinary3minornecessities. ActualthreeleadingYcolumns syzygies fromQrows(1,4,j),j6/8/10 cancelboth x0x2,bx2 withnoinverseminor. Positiveknownunitscale makespurebinaryS_j. Eachnew3binaryadjugatefirstrow times(1,X,X²) givesdet necessary. OriginalbinaryQ0/Qj4x4Sylvesterlastadjugaterow times(X³,X²,X,1) givesdet necessary, noLCinversionincludingdegreefalls. Allactualadjugatecolumns regenerated; onlyprovedASunitcontentsandnumericunitsremoved.'})

def positive_h_zero_exclusion(source,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();H=(s-1)**2+s*l;a.units.append(H);P=[a.bound(fmpq_mpoly(t,a.C))for t in source['actual_primitive_nine_field_scalar_necessary_polynomials']];W=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['literal_positive_QQ_polynomial_weights']];assert len(P)==len(W)==9;full=a.z
 for F,G in zip(W,P):full=a.bound(full+a.pmul(F,G))
 target=a.pmul(a.pmul(a.pmul((n-3)*s,s-1),l*(n+l-3)),H);assert str(target)==fixed['expected_positive_AS_unit_target'];a.unit(target);Q=a.bound(fmpq_mpoly(fixed['expected_full_closed_k_minpoly_correction_quotient'],a.C));assert a.bound(a.pmul(Q,c.f)+target)==full
 return finish(a,st,{'actual_literal_QQ_positive_nine_weights':list(map(str,W)),'actual_original_closed_k_minpoly':str(c.f),'actual_full_polynomial_correction_quotient':str(Q),'actual_positive_known_AS_unit_target':str(target),'actual_target_proved_AS_unit_factorization':'(n-3)*s*(s-1)*l*(n+l-3)*((s-1)^2+s*l)','all_nine_original_scalar_positive_sum_equals_unit_mod_actual_f':True,'all_closed_original_qplus_r_one_h_zero_AS_empty':True,'h_is_AS_unit_on_entire_original_qplus_r_one_AS_domain':True,'logical_bridge':'LiteralfullnativeQQsum W_i P_i = T+f*Q. SourcePi areactualoriginalASnecessary. Onh0,f=0,T=(n-3)s(s-1)lM H isprovedASunitfromregularu/n-domain/230actualP/r1/231Hunit, contradiction. Allκconjugates/bothuroots/negativeNak. Thusallr1qplusASmusthaveh!=0. HunitisNOTextendedfromh0tothehunitbranch.'})

def h_unit_original_cubic_chart(previous):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();h=previous['fresh_r_one_known_unit_source_and_true_h_zero_phase_maps'];oldmons=list(map(tuple,h['actual_original_nine_phase_monomials']));R=[[a.decode(F)for F in row]for row in h['actual_r_one_necessary_frame']];
 for row in R:
  for F in row:a.unit(F[1])
 basis=[tuple(int(i==j)for i in range(4))for j in range(4)];x,hh,y,b=basis;forms=[{x:a.O},{x:a.norm(-(s*s-1),2*s),hh:a.norm(a.o,4*s),b:a.norm(-(3*s+1),4*s)},{y:a.O},{b:a.O}];backforms=[{x:a.O},{x:a.poly(2*(s*s-1)),hh:a.poly(4*s),b:a.poly(3*s+1)},{y:a.O},{b:a.O}]
 def pmul(P,Q):
  out={}
  for mo,F in P.items():
   for mm,G in Q.items():loc=tuple(u+v for u,v in zip(mo,mm));out[loc]=c.add(out.get(loc,a.Z),c.mul(F,G))
  out={mo:F for mo,F in out.items()if F[0]};assert sum(len(F[0].to_dict())+len(F[1].to_dict())for F in out.values())<=100000
  for mo in out:assert max(mo)<=100
  return out
 def transform(P,linear):
  out={}
  for mo,F in P.items():
   term={tuple(0 for _ in mo):F}
   for j,e in enumerate(mo):
    for _ in range(e):term=pmul(term,linear[j])
   for mm,G in term.items():out[mm]=c.add(out.get(mm,a.Z),G)
  return{mo:F for mo,F in out.items()if F[0]}
 oldrows=[{mo:F for mo,F in zip(oldmons,row)if F[0]}for row in R];newrows=[transform(row,forms)for row in oldrows]
 for old,new in zip(oldrows,newrows):
  back=transform(new,backforms);assert set(back)==set(old)
  for mo in old:assert not c.sub(back[mo],old[mo])[0]
 anchor=newrows[0];assert anchor.get((0,1,1,0),a.Z)==a.norm(a.o,4*s);assert all(not mo[2]or mo==(0,1,1,0)for mo in anchor);q={mo:F for mo,F in anchor.items()if not mo[2]};yc=[];records=[];hpoly={hh:a.O}
 for i,row in enumerate(newrows):
  linear={};constant={}
  for mo,F in row.items():
   assert mo[2]<=1
   if mo[2]:mm=list(mo);mm[2]-=1;linear[tuple(mm)]=F
   else:constant[mo]=F
  left=pmul(hpoly,row);right=pmul(linear,anchor);full=dict(left)
  for mo,F in right.items():full[mo]=c.sub(full.get(mo,a.Z),c.mul(a.poly(4*s),F))
  full={mo:F for mo,F in full.items()if F[0]};assert all(not mo[2]and sum(mo)==3 for mo in full)
  for F in full.values():a.unit(F[1])
  direct=pmul(hpoly,constant);product=pmul(linear,q)
  for mo,F in product.items():direct[mo]=c.sub(direct.get(mo,a.Z),c.mul(a.poly(4*s),F))
  direct={mo:F for mo,F in direct.items()if F[0]};assert set(direct)==set(full)
  for mo in full:assert not c.sub(direct[mo],full[mo])[0]
  records.append({'owner':i,'actual_forward_h_phase_original_quadric':[[list(mo),a.encode(F)]for mo,F in sorted(row.items())],'actual_original_linear_x2_coefficient':[[list(mo),a.encode(F)]for mo,F in sorted(linear.items())],'actual_positive_cubic_h_Qi_minus4s_Li_Q0':[[[mo[0],mo[1],mo[3]],a.encode(F)]for mo,F in sorted(full.items())],'all_full_positive_phase_coefficients_backchecked':True})
 assert not records[0]['actual_positive_cubic_h_Qi_minus4s_Li_Q0']
 # y=-4s*q/h, with no unknown parameter coefficient inverse.
 for mo,F in q.items():yc.append({'monomial_x0_h_b':[mo[0],mo[1],mo[3]],'coefficient_in_minus4s_q':a.encode(c.mul(a.poly(-4*s),F))})
 return finish(a,st,{'actual_h_phase_change':'h=2(s²-1)x0+4s*x1+(3s+1)b','actual_inverse_x1_phase_coefficients_x0_h_b':[a.encode(forms[1][x]),a.encode(forms[1][hh]),a.encode(forms[1][b])],'all15_original_Q_forward_backward_h_phase_maps_exact':True,'actual_anchor_Q0_equals_h_x2_over4s_plus_q':[[[mo[0],mo[1],mo[3]],a.encode(F)]for mo,F in sorted(q.items())],'actual_global_x2_equals_minus4s_q_over_h_numerator':yc,'actual_all15_positive_original_cubic_records':records,'all15_positive_cubics_have_x2_degree_zero_and_total_phase_degree_three':True,'all_original_r_one_qplus_AS_have_unique_two_affine_phase_x0_h_with_h_unit_b_one_chart':True,'H_NOT_in_current_working_parameter_unit_list':str((s-1)**2+s*l)not in list(map(str,a.units)),'logical_bridge':'Byh0emptyhASunitforallr1qplus. Truephasechange det4s givesQ0=h*x2/(4s)+q(x0,h,b), all15fullforward/backmaps. Forall i,C_i=h*Q_i-4s*L_i*Q0=h*D_i-4s*L_i*q isactualhomogeneouscubicwithoutx2. Onhunit, x2=-4s*q/h andall15QequivalenttoallCi=0 plusanchorgraph. Withb=1 thereare2affinephasesx0,h (h!=0). Allparameterdenominatorsonlyn/s/l/Mknownunits, HNOTassumedunitoutsideh0. NecessaryoriginalQchart/equivalenceonthischart, NOTASsufficiency/existence/entirer1ASempty.'})
