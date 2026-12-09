"""Positive original-Q proof for the E-image ell-leading phase boundary.

All parameter/phase units are actual units at the given kappa point. No norm
of an unknown kappa-dependent unit is computed or inverted in this helper.
"""
import hashlib,json,signal,time
from flint import fmpq_mpoly
from first_I_reflected_regular_points import archive
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,finish
from first_I_diagonal_qplus_h_zero_n_leading_unit import matched_h_zero_source
from verify_first_I_diagonal_qplus_h_zero_A_pm_one_exclusion import CERT as BASE240

INPUT='research_inputs/first_I_diagonal_qplus_h_zero_E_ell_leading_zero_literal_n_leading_Y_quotients_nine_QQ_unit_weights.json.gz'


def global_E_image(previous):
 st=time.monotonic();signal.alarm(120);oa=arithmetic(('n','s','r','l','k'));c=Closed();c.a=a=arithmetic(('s','r','l','w','k'));s,r,l,w,k=a.C.gens();c.k=k;c.f=k*k+2*k-1;oldbound=a.bound
 def bound(P):
  P=oldbound(P)
  for m in P.to_dict():assert 2*int(m[0])+int(m[1])+int(m[2])<=100 and int(m[1])+int(m[2])<=100
  return P
 a.bound=bound;H=a.bound((s-r)*(s-r*r)+s*r*l);a.units=[s,s-1,s+1,r,r-1,l,H,s-r,s-r*r,w];src=previous['fresh_original_inverse_phase_closed_n_leading_all15_and_all30_row_backmaps']
 def mapped(F):
  F=oa.decode(F);assert F[1]==oa.o and all(not m[0]for m in F[0].to_dict());return a.bound(a.C.from_dict({(int(m[1]),int(m[2]),int(m[3]),0,int(m[4])):q for m,q in F[0].to_dict().items()}))
 An=a.z;Bn=a.z
 for j,F in enumerate(src['actual_global_reference_n_leading_coefficients_w0_w1_w2']):An=a.bound(An+a.pmul(mapped(F),w**j))
 for j,F in enumerate(src['actual_global_reference_n_constant_coefficients_w0_w1_w2']):Bn=a.bound(Bn+a.pmul(mapped(F),w**j))
 E1=a.bound(r*(s-r));E0=a.bound(r*(s-1)*l-(s-r)*(r*r+r+1));raw=a.bound(a.pmul(An,E0)-a.pmul(E1,Bn));fq,red=divmod(raw,c.f);assert a.bound(a.pmul(fq,c.f)+red)==raw;rr,ww=c.normalize([a.poly(a.bound(red))],[a.O]);assert rr[0][1]==a.o;P=rr[0][0];V=a.bound(s-r+(k+2)*r*(r-1)*w);C=a.bound((s-r*r)*(s-r)**2);a.unit(C);shown=a.bound((C+a.pmul(s*r*l,V))/4);assert not c.sub(a.poly(P),a.poly(shown))[0]
 assert not coefficient(a,P,2,2);assert coefficient(a,P,2,1)==a.bound(s*r*V/4);assert coefficient(a,P,2,0)==a.bound(C/4)
 return finish(a,st,{'actual_reference_n_leading':str(An),'actual_reference_n_constant':str(Bn),'actual_positive_E_image_before_k_reduction':str(raw),'actual_full_k_minpoly_quotient':str(fq),'actual_known_base_and_w_unit_E_image_scale':a.encode(ww[0]),'actual_primitive_E_image':str(P),'actual_E_ell_leading_phase_V':str(V),'actual_unit_E_image_constant_times_four':str(C),'actual_ell_leading_coefficient':str(coefficient(a,P,2,1)),'logical_bridge':'On originalreferenceAn*n+Bn=0, displayedimage=An*E. Anunit241andEunit239=>primitiveimageunit; onlyprovedbase/wunitsremoved. ItsellLCissrV/4andconstantC/4unit240. VunitwillfollowONLYafterclosedVzeroexclusion.'})


def closed_V_zero_original_ell_source(previous):
 st=time.monotonic();signal.alarm(120);p=archive(BASE240);assert hashlib.sha256(json.dumps(p,sort_keys=True,separators=(',',':')).encode()).hexdigest()==previous['fresh240_whole_closed_A_pm_one_AS_empty_and_global_s_minus_r_squared_unit_sha256'];old=matched_h_zero_source(p);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();a.units=[n,n-1,n+1,n-3,s,s-1,s+1,r,r-1,s-r,s-r*r];O=[[a.decode(F)for F in row]for row in old['fresh_true_general_phase_h_zero_all15_binary_source']['actual_h_zero_necessary_frame']];wg=a.norm(-k*(s-r),r*(r-1));Xg=c.mul(c.sub(a.O,wg),a.poly(a.C.constant(1)/2));assert c.red(k*(k+2))==a.o;assert not c.add(a.poly(s-r),c.mul(a.poly((k+2)*r*(r-1)),wg))[0];Q=[];graphrows=[]
 for row in O:
  const=c.add(c.add(c.mul(c.mul(wg,wg),row[0]),c.mul(c.mul(Xg,wg),row[2])),c.mul(c.mul(Xg,Xg),row[4]));lead=c.add(c.mul(wg,row[1]),c.mul(Xg,row[3]));R,W=c.normalize([const,lead],[a.O]);assert all(F[1]==a.o for F in R);assert sum(len(F[0].to_dict())for F in R)<=100000
  for F,G in zip([const,lead],R):assert not c.sub(c.mul(F,W[0]),G)[0]
  Q.append(R);graphrows.append(a.encode(W[0]))
 assert not Q[0][1][0];ref=Q[0][0][0];A=coefficient(a,ref,3,1);B=coefficient(a,ref,3,0);assert a.bound(a.pmul(A,l)+B)==ref;An=coefficient(a,B,0,1);assert An and not coefficient(a,A,0,1);full=a.bound(a.pmul(s-r,A)-a.pmul(s-1,An));assert not full%c.f;assert a.pmul(full//c.f,c.f)==full;Arelation=str(full//c.f)
 prior=previous['fresh_original_inverse_phase_closed_n_leading_all15_and_all30_row_backmaps'];actual=a.Z
 for j,F in enumerate(prior['actual_global_reference_n_leading_coefficients_w0_w1_w2']):
  F=a.decode(F)
  for _ in range(j):F=c.mul(F,wg)
  actual=c.add(actual,F)
 assert not c.sub(c.mul(actual,a.decode(graphrows[0])),a.poly(An))[0]
 rows=[];records=[]
 for i,row in enumerate(Q):
  d=max([0]+[int(F[0].degrees()[3])for F in row]);rr=[];rec=[]
  for F,D in row:
   assert D==a.o;co=[coefficient(a,F,3,j)for j in range(d+1)];raw=a.z
   for j,C in enumerate(co):raw=a.bound(raw+a.pmul(a.pmul(C,(-B)**j),A**(d-j)))
   qs=[a.z]*d
   for j in range(1,d+1):
    for h in range(j):qs[j-1-h]=a.bound(qs[j-1-h]+a.pmul(a.pmul(co[j],A**(d-1-h)),(-B)**h))
   for t in range(d+1):
    rhs=a.z
    if t<d:rhs=a.bound(rhs+a.pmul(B,qs[t]))
    if t>0:rhs=a.bound(rhs+a.pmul(A,qs[t-1]))
    assert a.bound(a.pmul(A**d,co[t])-(raw if t==0 else a.z))==rhs
   assert sum(len(F.to_dict())for F in qs)<=100000;fq,P=divmod(raw,c.f);assert a.bound(a.pmul(fq,c.f)+P)==raw;rr.append(a.poly(a.bound(P)));rec.append({'actual_positive_ell_graph_quotient_coefficients':list(map(str,qs)),'actual_full_k_minpoly_quotient':str(fq)})
  R,W=c.normalize(rr,[a.O]);assert sum(len(F[0].to_dict())for F in R)<=100000;rows.append(R);records.append({'actual_original_row':i,'actual_original_ell_degree':d,'actual_full_positive_graph_records':rec,'actual_output_known_unit_scale':a.encode(W[0])})
 images={};image_records={};H=(s-r)*(s-r*r)+s*r*l;E=r*(s-r)*n+r*(s-1)*l-(s-r)*(r*r+r+1);J=r*n*n+((r+1)*l-r*r-4*r-1)*n+l*l-3*(r+1)*l+3*(r*r+r+1)
 for name,P in [('ELL',l),('H',H),('E',E),('J',J),('N_LEADING',An),('ELL_LEADING',A)]:
  d=max(0,int(P.degrees()[3]));raw=a.z
  for j in range(d+1):raw=a.bound(raw+a.pmul(a.pmul(coefficient(a,P,3,j),(-B)**j),A**(d-j)))
  reduced=c.red(raw);R,W=c.normalize([a.poly(reduced)],[a.O]);images[name]=str(R[0][0]);image_records[name]={'actual_original_ell_degree':d,'actual_full_k_minpoly_quotient':str((raw-reduced)//c.f),'actual_known_base_unit_scale':a.encode(W[0])}
 return finish(a,st,{'actual_w_graph':a.encode(wg),'actual_original15_two_component_closed_w_source':[[a.encode(F)for F in row]for row in Q],'actual_closed_w_known_row_scales':graphrows,'actual_reference_ell_leading':str(A),'actual_reference_ell_constant':str(B),'actual_reference_n_leading':str(An),'actual_positive_ell_leading_n_leading_backmap_f_quotient':Arelation,'actual_global241_n_leading_unit_backmap_native_exact':True,'actual_all15_ell_eliminated_source':[[a.encode(F)for F in row]for row in rows],'actual_all15_positive_ell_homogeneous_records':records,'actual_primitive_actual_AS_unit_images':images,'actual_AS_unit_image_positive_records':image_records,'logical_bridge':'ClosedV0giveswgraphwithonlyknownbaseunitden;Anisactual241nleadingtimesprovedrowunit; (s-r)A=(s-1)An=>AunitwithoutNormAn. EachactualellhomogeneousimageusesAell+BidealwithFULLk<=4. ActualAn/H/ell/JimagesASunits,NOTtheirnorms. Alloriginal15Qretained.'})


def literal_Y_unit_column_quotients(source,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();a.units=[n,n-1,n+1,n-3,s,s-1,s+1,r,r-1,s-r,s-r*r];U=a.bound(fmpq_mpoly(source['actual_primitive_actual_AS_unit_images']['N_LEADING'],a.C));R=[[a.decode(F)for F in row]for row in source['actual_all15_ell_eliminated_source']];literal=fixed['actual_literal_fifteen_Y_column_quotients'];assert len(literal)==15;rows=[];records=[]
 for i,row in enumerate(R):
  V=a.decode(literal[i]);a.unit(V[1]);assert V[0].degrees()[4]<=1;left=a.bound(a.pmul(a.pmul(U,V[0]),row[1][1])-a.pmul(row[1][0],V[1]));Q,rem=divmod(left,c.f);assert not rem;assert a.pmul(Q,c.f)==left;rr,ww=c.normalize([row[0],V],[a.O]);assert all(F[1]==a.o for F in rr);assert sum(len(F[0].to_dict())for F in rr)<=100000;rows.append(rr);records.append({'actual_original_row':i,'actual_literal_positive_Y_quotient':a.encode(V),'actual_positive_f_quotient':str(Q),'actual_known_base_row_scale':a.encode(ww[0])})
 return finish(a,st,{'actual_n_leading_unit':str(U),'actual_all15_reduced_source':[[a.encode(F)for F in row]for row in rows],'actual_literal_quotient_records':records,'unknown_Norm_of_n_leading_not_computed_or_inverted':True,'actual_remaining_phase_coordinate':'Ynew=U*(Y/Z), actualunitU, notanewparentparameterorstoragealias'})


def nine_positive_unit_and_global_V(source,columns,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();a.units=[n,n-1,n+1,n-3,s,s-1,s+1,r,r-1,s-r,s-r*r];sel=[1,2,3,4,5,7,8,9,10];assert fixed['actual_selected_original_source_indices']==sel;R=[[a.decode(F)for F in row]for row in columns['actual_all15_reduced_source']];P=[[F[0]for F in R[i]]for i in sel];W=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['actual_literal_nine_QQ_weights']];assert len(W)==9 and sum(len(F.to_dict())for F in W)<=100000
 for F in W:assert F.degrees()[0]<=2 and F.degrees()[1]<=4 and F.degrees()[2]<=32 and F.degrees()[3]<=0 and F.degrees()[4]<=1
 U={name:a.bound(fmpq_mpoly(t,a.C))for name,t in source['actual_primitive_actual_AS_unit_images'].items()};T=a.pmul(a.pmul(a.bound(s*(s-1)**2*(r-1)*(s-r)**2*(s-r*r)**2),U['N_LEADING']),U['H']);assert str(T)==fixed['actual_raw_positive_unit_target'];corr=[]
 for j in range(2):
  full=a.z
  for i in range(9):full=a.bound(full+a.pmul(W[i],P[i][j]))
  target=T if j==0 else a.z;Q,rem=divmod(full-target,c.f);assert not rem;assert a.bound(a.pmul(Q,c.f)+target)==full;corr.append(str(Q))
 return finish(a,st,{'actual_selected_original_source_indices':sel,'actual_nine_two_component_sources':[[str(F)for F in row]for row in P],'actual_literal_nine_QQ_weights':list(map(str,W)),'actual_raw_positive_unit_target':str(T),'actual_full_two_k_minpoly_corrections':corr,'all_closed_original_h_zero_V_zero_AS_empty':True,'actual_global_h_zero_E_ell_leading_phase_unit':'(s-r)*Z+(k+2)*r*(r-1)*b','logical_bridge':'NineoriginalQnecessitiesgiveT=0bytwoFULLk2QQidentities; TproductofprovedbaseunitsandactualAn/Himages. NoNormimageunitassumption. ClosedV0ASemptythereforeVandhomogeneous(s-r)Z+(k+2)r(r-1)bASunitonh0. GlobalEprimitiveellLCsrV/4andconstant(s-r²)(s-r)²/4bothunits. Nooutsideh0unit/wholeh0exclusion/ASsufficiency/fullAS4claim.'})
