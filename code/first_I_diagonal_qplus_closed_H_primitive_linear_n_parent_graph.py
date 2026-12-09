"""Positive primitive w-linear necessity and its exact open/closed parent atlas.
The unknown leading factor is inverted only on its explicitly declared open.
"""
import signal,time,resource
from flint import fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient,primitive,finish
from first_I_diagonal_qplus_closed_H_trace_e_special_unit_monic_three import working,reduce_k

def begin():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2))
 return st

def positive_linear_source(previous263):
 st=begin();a=working(('u','y','w','p','k'),[4,3,6,5,0]);U,Y,W,P,K=a.C.gens()
 src=previous263['fresh_genuine_w_two_way_original_graph_all_five_sources_and_units']
 F=[a.bound(fmpq_mpoly(t,a.C))for t in src['actual_five_w_phase_polynomials']]
 assert previous263['actual_7u_plus_k_minus_3_unit_on_entire_current_H0_AS_domain']
 assert previous263['adopted262_source_canonical_sha256']
 cubic=F[1];lc=coefficient(a,cubic,2,3);A=a.bound(lc//P);assert a.pmul(A,P)==lc
 records=[];rows=[];refs=0;cache=[]
 for i in [0,2]:
  top=coefficient(a,F[i],2,3);C=a.bound(top//P);assert a.pmul(C,P)==top
  left=a.pmul(A,F[i]);right=a.pmul(C,cubic);raw=a.bound(left-right);red,Qf=reduce_k(a,raw)
  row=primitive(a,red);scale=red.leading_coefficient()/row.leading_coefficient();assert scale
  assert a.pmul(a.C.constant(scale),row)==red;assert int(row.degrees()[2])==2
  rows.append(row);refs+=sum(len(q.to_dict())for q in [left,right,raw,Qf]);cache+=[top,C,red]
  records.append({'actual_original_source_index':i,'actual_source_multiplier':str(A),'actual_cubic_multiplier':str(C),'actual_full_source_product':str(left),'actual_full_cubic_product':str(right),'actual_raw_positive_difference':str(raw),'actual_f_correction':str(Qf),'actual_nonzero_QQ_scale':str(scale),'actual_necessary_quadratic':str(row)})
 L0=coefficient(a,rows[0],2,2);L1=coefficient(a,rows[1],2,2);left=a.pmul(L1,rows[0]);right=a.pmul(L0,rows[1]);raw=a.bound(left-right);G,Qf=reduce_k(a,raw);linear=primitive(a,G);scale=G.leading_coefficient()/linear.leading_coefficient()
 assert scale and a.pmul(a.C.constant(scale),linear)==G and int(linear.degrees()[2])==1
 refs+=sum(len(q.to_dict())for q in [left,right,raw,Qf]);phase=refs+sum(len(q.to_dict())for q in F+rows+cache+[A,lc,L0,L1,G,linear]);assert phase<=100000
 return finish(a,st,{'actual_two_quadratic_positive_source_records':records,'actual_two_necessary_quadratics':list(map(str,rows)),'actual_first_quadratic_leading':str(L0),'actual_second_quadratic_leading':str(L1),'actual_full_first_cross_product':str(left),'actual_full_second_cross_product':str(right),'actual_full_raw_linear_difference':str(raw),'actual_linear_f_correction':str(Qf),'actual_nonzero_QQ_linear_scale':str(scale),'actual_w_linear_necessary_source':str(linear),'actual_reference_terms':refs,'actual_full_phase_terms':phase,'logical_bridge':'All source inputs are the adopted263 positive genuine w chart. Each quadratic follows from the full positive cubic leading cancellation with the already known actual p unit and only nonzero QQ normalization. Their full cross-product cancels w2, giving a linear necessary equation on the entire current AS domain, with original k and every conjugate retained. No new unknown parent factor is inverted.'})

def primitive_unit_content_and_parent_coefficients(previous263,source):
 st=begin();a=working(('u','y','w','p','k'),[4,3,6,5,0]);U,Y,W,P,K=a.C.gens();G=a.bound(fmpq_mpoly(source['actual_w_linear_necessary_source'],a.C));B=a.bound(7*U+K-3);lp=a.bound(P+4+2*K)
 assert previous263['actual_7u_plus_k_minus_3_unit_on_entire_current_H0_AS_domain']
 refs=0;recs=[]
 def divide_field_linear(G,var,b0,b1):
  nonlocal refs
  # b1 is a nonzero QQ scalar. Original k is never represented by an alias.
  assert b1.is_constant()and b1;lc=b1.leading_coefficient();rem=G;quot=a.z;steps=[]
  divisor=a.bound(b1*a.C.gens()[var]+b0)
  while rem and int(rem.degrees()[var])>0:
   degree=int(rem.degrees()[var]);term=a.bound(coefficient(a,rem,var,degree)/lc*a.C.gens()[var]**(degree-1));prod=a.pmul(term,divisor);raw=a.bound(rem-prod);new,qf=reduce_k(a,raw)
   assert not new or int(new.degrees()[var])<degree;quot=a.bound(quot+term);refs+=len(prod.to_dict())+len(qf.to_dict());steps.append({'actual_degree_before':degree,'actual_quotient_term':str(term),'actual_f_correction':str(qf)});rem=new
  assert not rem,'EXPECTED_ACTUAL_KNOWN_UNIT_LINEAR_DIVISIBILITY'
  full=a.pmul(divisor,quot);r,qf=reduce_k(a,a.bound(G-full));assert not r;refs+=len(full.to_dict())+len(qf.to_dict())
  return quot,{'actual_divisor':str(divisor),'actual_full_input':str(G),'actual_quotient':str(quot),'actual_full_native_divisor_product':str(full),'actual_final_f_correction':str(qf),'actual_synthetic_steps':steps}
 current=G
 for D in [Y+1]:
  q,r=divmod(current,D);a.bound(q);assert not r;full=a.pmul(D,q);assert full==current;refs+=len(full.to_dict());recs.append({'actual_divisor':str(D),'actual_input':str(current),'actual_quotient':str(q),'actual_full_native_product':str(full)});current=q
 current,brecord=divide_field_linear(current,0,K-3,a.C.constant(7));current,lprecord=divide_field_linear(current,3,4+2*K,a.o);H=primitive(a,current);scale=current.leading_coefficient()/H.leading_coefficient();assert scale and a.pmul(a.C.constant(scale),H)==current
 c0=coefficient(a,H,2,0);V=coefficient(a,H,2,1);assert V and not any(m[2]for m in V.to_dict());A,arecord=divide_field_linear(c0,1,-a.o,a.o);assert A and not any(m[2]for m in A.to_dict())
 rawunit=a.pmul(a.pmul(B,Y+1),lp);full=a.pmul(rawunit,H);full=a.pmul(a.C.constant(scale),full);r,qf=reduce_k(a,a.bound(G-full));assert not r;refs+=len(full.to_dict())+len(qf.to_dict())
 reconstructed=a.bound(a.pmul(V,W)+c0);assert reconstructed==H
 phase=refs+sum(len(q.to_dict())for q in [G,current,H,B,lp,c0,V,A,rawunit,full,qf,reconstructed]);phase+=sum(len(fmpq_mpoly(r[key],a.C).to_dict())for r in [brecord,lprecord,arecord]for key in ['actual_quotient','actual_final_f_correction']);assert phase<=100000
 return finish(a,st,{'actual_removed_global_parent_unit':str(rawunit),'actual_nonzero_QQ_normalization':str(scale),'actual_y_unit_exact_division_records':recs,'actual_B_unit_full_field_division_record':brecord,'actual_LP_unit_full_field_division_record':lprecord,'actual_primitive_w_linear_necessary_polynomial':str(H),'actual_parent_constant_coefficient':str(c0),'actual_parent_linear_coefficient_V':str(V),'actual_parent_constant_parent_unit_quotient_A':str(A),'actual_known_global_constant_unit':str(Y-1),'actual_constant_parent_unit_full_field_division_record':arecord,'actual_full_original_linear_positive_unit_multiple':str(full),'actual_original_linear_unit_multiple_f_correction':str(qf),'actual_reference_terms':refs,'actual_full_phase_terms':phase,'logical_bridge':'Only the already proved actual global units (7u+k-3),(y+1),(p+4+2k) and a nonzero QQ scalar are removed from the entire linear equation. Synthetic division keeps every full actual-k2 product and explicit f corrections; its leading divisor coefficients are QQ scalars7 and1. The primitive equation is V*w+(y-1)*A=0 modulo f. V and A are parent polynomials, neither claimed to be a global ASunit.'})

def exact_open_rational_n_graph_and_closed_exception(previous263,primitive_source):
 st=begin();a=working(('u','y','w','p','k'),[4,3,6,5,0]);U,Y,W,P,K=a.C.gens();src=primitive_source;V=a.bound(fmpq_mpoly(src['actual_parent_linear_coefficient_V'],a.C));A=a.bound(fmpq_mpoly(src['actual_parent_constant_parent_unit_quotient_A'],a.C));c0=a.bound(fmpq_mpoly(src['actual_parent_constant_coefficient'],a.C));H=a.bound(fmpq_mpoly(src['actual_primitive_w_linear_necessary_polynomial'],a.C));constantunit=a.bound(Y-1);lp=a.bound(P+4+2*K)
 full=a.pmul(constantunit,A);assert not reduce_k(a,a.bound(full-c0))[0]
 chart=previous263['fresh_genuine_w_two_way_original_graph_all_five_sources_and_units'];a.units=[a.bound(fmpq_mpoly(t,a.C))for t in chart['actual_known_w_AS_unit_numerators']]+[7*U+K-3]
 for q in [U,1-U,W,lp]:assert a.unit(q)
 d=a.bound(Y*Y-1+U);slope=a.norm(4*(1-U),a.pmul(U,d));zero=a.norm(3*Y*Y+1-U,d);assert a.unit(slope[0])and a.unit(slope[1])
 oldn=a.decode(previous263['fresh_global_actual_parent_unit_monic_cubic_ambient_cover_and_n_true_trace_graphs']['actual_n_fraction']);assert oldn==a.add(zero,a.mul(slope,a.poly(W)))
 wg=a.norm(-c0,V);nn=a.bound(a.pmul(a.pmul(U,3*Y*Y+1-U),V)-a.pmul(4*(1-U),c0));nd=a.pmul(a.pmul(U,d),V);ng=a.norm(nn,nd);assert ng==a.add(zero,a.mul(slope,wg))
 assert not a.add(a.mul(a.poly(V),wg),a.poly(c0))[0];qf=a.z
 phase=sum(len(q.to_dict())for q in [V,A,c0,H,lp,full,d,nn,nd,qf])+sum(len(q.to_dict())for f in [slope,zero,oldn,wg,ng]for q in f);assert phase<=100000
 return finish(a,st,{'actual_parent_open_equation_V':str(V),'actual_parent_closed_equations_A_and_V':[str(A),str(V)],'actual_open_w_rational_graph':a.encode(wg),'actual_open_n_rational_graph':a.encode(ng),'actual_open_n_graph_numerator':str(nn),'actual_open_n_graph_denominator':str(nd),'actual_n_affine_w_unit_slope':a.encode(slope),'all_closed_parent_V_nonzero_necessary_w_and_n_fibre_empty_or_one_reduced_point':True,'all_actual_AS_parent_V_zero_implies_A_zero_and_conversely':True,'unknown_V_never_inverted_on_closed_exception':True,'closed_A_V_zero_retains_adopted263_all_five_sources_and_monic_w_three':True,'actual_full_phase_terms':phase,'logical_bridge':'At an actual AS point w and y-1 are units. The primitive necessary equation V*w+(y-1)*A=0 therefore gives V=0 iff A=0. On the declared parent open V!=0, the literal linear equation gives the unique w=-c0/V and hence the displayed rational original n. Each closed necessary fibre is empty or one reduced point. On the entire complementary parent part A=V=0 both coefficients vanish, so the linear equation imposes no w restriction; retain all adopted263 sources and the degree-three ambient cover there. No claim that A or V is a global unit, that this closed exception is empty/finite/a curve, that the p-unfixed six bound improves, or that AS existence/sufficiency/isomorphisms/fullAS4 are completed. No parent-dependent conjugate or root-branch Norm is inverted.'})
