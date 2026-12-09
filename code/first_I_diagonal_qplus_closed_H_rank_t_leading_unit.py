"""Closed leading-coefficient exclusion using original k and literal QQ weights."""
import signal,time
from flint import fmpq,fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,finish

INPUT='research_inputs/first_I_diagonal_qplus_closed_H_rank_pair23_t_leading_closed_a_elimination_five_QQ_unit_weights.json.gz'

def working():
 a=arithmetic(('a','j','t','v','k'));base=a.bound
 def bound(P):
  P=base(P);assert all(2*m[0]+3*m[1]+4*m[2]+2*m[3]<=100 for m in P.to_dict()),'actual monomial physical degree exceeds100';return P
 a.bound=bound;return a

def closed_leading_sources(previous,fixed):
 st=time.monotonic();signal.alarm(120);a=working();A,J,T,V,K=a.C.gens();f=K*K+2*K-1;refs=0;redterms=0;pmul=a.pmul
 def mul(F,G):
  nonlocal refs
  R=pmul(F,G);refs+=len(R.to_dict());assert refs<=100000;return R
 a.pmul=mul
 def red(P):
  nonlocal redterms
  q,r=divmod(a.bound(P),f);a.bound(q);a.bound(r);assert a.bound(mul(q,f)+r)==P;redterms+=len(q.to_dict())+len(r.to_dict());return r
 old=previous['fresh_five_actual_rational_parent_inverse_phase_equations_early_known_unit_positive_backmaps'];P=[a.bound(fmpq_mpoly(s,a.C))for s in old['actual_five_primitive_rational_parent_phase_polynomials']];units=[a.bound(fmpq_mpoly(s,a.C))for s in old['actual_known_AS_unit_factors']]
 rec=next(r for r in previous['fresh_all_ten_small_parent_rank_minor_full_k2_known_unit_primitive_backmaps']['actual_ten_small_rank_one_necessary_scalar_records']if r['actual_row_pair']==[2,3]);P23=a.bound(fmpq_mpoly(rec['actual_primitive_rank_one_necessary_parent_scalar'],a.C))
 h1=a.bound((651*J*J+332*J-345)*K-269*J*J-135*J+144);h0=a.bound((996*J**3+332*J*J-384*J+332)*K-413*J**3-135*J*J+163*J-135);H=a.bound(A*h1+h0);factor=a.bound(-fmpq(4503599627370496,9)*(A+2)*J*J);lc=coefficient(a,P23,2,2);assert lc==mul(factor,H)
 W=[a.bound(fmpq_mpoly(s,a.C))for s in fixed['actual_h0_h1_literal_numeric_K_Bezout_weights']];assert len(W)==2
 full=a.bound(mul(W[0],h0)+mul(W[1],h1));Qb,rem=divmod(full-a.o,f);a.bound(Qb);assert not rem;assert a.bound(a.o+mul(Qb,f))==full
 c=a.bound(10-26*K);cinv=a.bound(-(31+13*K)/28);assert not red(mul(c,cinv)-a.o);assert fmpq(10)**2-2*fmpq(10)*(-26)-fmpq(-26)**2==-56
 graph,rem=divmod(a.bound(H-c*(A-2)),J+1);a.bound(graph);assert not rem;assert a.bound(mul(J+1,graph)+mul(c,A-2))==H
 closedunits=[h1,J+1];unitrecords=[];records=[];outputs=[];cache=0
 def substitute(F):
  nonlocal cache
  d=int(F.degrees()[0]);cc=[coefficient(a,F,0,e)for e in range(d+1)];pw=[a.o]
  for i in range(d):pw.append(red(mul(pw[-1],h1)))
  cache+=sum(len(g.to_dict())for g in cc+pw);total=a.z;stages=[]
  for e in range(d,-1,-1):
   left=mul(total,-h0);right=mul(cc[e],pw[d-e]);total=red(a.bound(left+right));stages.append({'actual_a_degree':e,'actual_full_left_product':str(left),'actual_full_right_product':str(right),'actual_reduced_sum':str(total)})
  return total,d,stages
 for i,U in enumerate(units):
  G,d,stages=substitute(U);closedunits.append(G);unitrecords.append({'actual_original_unit_index':i,'actual_h1_denominator_power':d,'actual_new_unit_numerator':str(G),'actual_horner_stages':stages})
 a.units=closedunits
 for i,F in enumerate(P):
  before,d,stages=substitute(F);G=before;removed=a.o;factors=[]
  for j,U in enumerate(closedunits):
   while G:
    Q,R=divmod(G,U)
    if R:break
    G=a.bound(Q);removed=mul(removed,U);factors.append(j)
  assert a.unit(removed);assert mul(removed,G)==before
  outputs.append(G);records.append({'actual_source_index':i,'actual_h1_denominator_power':d,'actual_horner_stages':stages,'actual_removed_closed_unit_indices':factors,'actual_removed_known_closed_AS_unit':str(removed),'actual_primitive_closed_LC_phase_source':str(G)})
 phase=refs+redterms+cache+sum(len(F.to_dict())for F in P+units+closedunits+outputs+W+[h0,h1,H,factor,lc,P23,full,Qb,c,cinv,graph]);assert phase<=100000
 return finish(a,st,{'actual_closed_LC_equation':str(H),'actual_linear_a_coefficient':str(h1),'actual_constant_a_coefficient':str(h0),'actual_original_P23_t2_coefficient':str(lc),'actual_LC_known_unit_factor':str(factor),'actual_h0_h1_literal_numeric_K_Bezout_weights':list(map(str,W)),'actual_h0_h1_full_Bezout_sum':str(full),'actual_h0_h1_k_minpoly_correction':str(Qb),'actual_j_plus_one_closed_unit_graph':str(graph),'actual_j_plus_one_numeric_K_constant':str(c),'actual_j_plus_one_numeric_K_constant_inverse':str(cinv),'actual_numeric_K_constant_norm':-56,'actual_closed_LC_known_AS_unit_factors':list(map(str,closedunits)),'actual_five_primitive_closed_LC_phase_polynomials':list(map(str,outputs)),'actual_closed_unit_backmap_records':unitrecords,'actual_closed_phase_source_records':records,'actual_reference_terms':refs,'actual_reduction_quotient_and_remainder_terms':redterms,'actual_source_coefficient_and_denominator_power_cache_terms':cache,'actual_full_phase_terms':phase,'logical_bridge':'On Hlc=0, h0+h1*a=0 and literal Bezout(h0,h1)=1 force h1 an actual unit. The graph Hlc=(j+1)*G+(10-26k)*(a-2) with constant norm -56 forces j+1 an actual unit. Therefore the genuine substitution a=-h0/h1 retains all closed values; cleared images of the adopted19 units remain actual units. Only exact products of these actual units are removed from the five adopted phase equations. No parent-dependent conjugate Norm is inverted.'})

def literal_closed_unit(source,fixed):
 st=time.monotonic();signal.alarm(120);a=working();A,J,T,V,K=a.C.gens();P=[a.bound(fmpq_mpoly(s,a.C))for s in source['actual_five_primitive_closed_LC_phase_polynomials']];W=[a.bound(fmpq_mpoly(s,a.C))for s in fixed['actual_literal_five_QQ_closed_phase_weights']];assert len(P)==len(W)==5;target=a.bound(J*(T+1)**2*(V+1));assert str(target)==fixed['actual_known_closed_AS_unit_target'];full=a.z;refs=0;inp=sum(len(g.to_dict())for g in P+W+[target])
 for F,w in zip(P,W):
  G=a.pmul(w,F);refs+=len(G.to_dict());full=a.bound(full+G);assert refs+inp<=100000
 f=K*K+2*K-1;q,r=divmod(full-target,f);a.bound(q);assert not r,'literal QQ closed leading-coefficient unit identity failed';corr=a.pmul(q,f);refs+=len(corr.to_dict());assert full==a.bound(target+corr);phase=refs+inp+sum(len(F.to_dict())for F in[full,q,corr]);assert phase<=100000
 # A changed literal weight must fail against the actual nonzero source.
 changed=a.bound(full+P[0]-target);_,changed_remainder=divmod(changed,f);assert changed_remainder==P[0]and changed_remainder
 return finish(a,st,{'actual_five_closed_phase_sources':list(map(str,P)),'actual_literal_five_QQ_closed_phase_weights':list(map(str,W)),'actual_known_closed_AS_unit_target':str(target),'actual_full_unreduced_sum':str(full),'actual_k_minpoly_correction':str(q),'actual_reference_terms':refs,'actual_input_terms':inp,'actual_full_phase_terms':phase,'actual_changed_literal_weight_rejected':True,'closed_Hlc_zero_original_AS_empty':True,'actual_Hlc_is_unit_on_entire_current_closed_H0_AS_domain':True,'logical_bridge':'The target j*(t+1)^2*(v+1) is an actual unit on the adopted entire AS domain. All five primitive equations vanish on the Hlc=0 closed AS part by the fresh genuine a-elimination and positive known-unit backmaps. The literal full-k2 identity therefore excludes that entire closed part, including every original k conjugate. Only after this exclusion Hlc is added as an actual k-dependent parent unit; its conjugate Norm is not declared a unit.'})
