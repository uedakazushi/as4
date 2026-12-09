"""All-closed s=-r exclusion and actual j+1/e+2 parent units."""
import signal,time
from flint import fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,finish
from first_I_diagonal_qplus_closed_H_original_parent_arithmetic import make_closed
INPUT='research_inputs/first_I_diagonal_qplus_closed_H_j_plus_one_closed_five_literal_QQ_unit_weights.json.gz'

def working():
 a=arithmetic(('a','j','t','v','k'));base=a.bound
 def bound(P):
  P=base(P);assert all(2*m[0]+3*m[1]+4*m[2]+2*m[3]<=100 for m in P.to_dict());return P
 a.bound=bound;return a

def closed_sources(previous):
 st=time.monotonic();signal.alarm(120);a=working();A,J,T,V,K=a.C.gens();src=previous['fresh_five_actual_rational_parent_inverse_phase_equations_early_known_unit_positive_backmaps'];P=[a.bound(fmpq_mpoly(s,a.C))for s in src['actual_five_primitive_rational_parent_phase_polynomials']];U=[a.bound(fmpq_mpoly(s,a.C))for s in src['actual_known_AS_unit_factors']];refs=0;pmul=a.pmul
 def mul(F,G):
  nonlocal refs
  R=pmul(F,G);refs+=len(R.to_dict());assert refs<=100000;return R
 a.pmul=mul
 def specialize(F):
  dd={}
  for m,q in F.to_dict().items():
   ea,ej,et,ev,ek=map(int,m);lab=(ea,0,et,ev,ek);dd[lab]=dd.get(lab,0)+q*(-1)**ej
  G=a.bound(a.C.from_dict(dd));Q,R=divmod(F-G,J+1);a.bound(Q);assert not R;full=mul(J+1,Q);assert a.bound(G+full)==F
  return G,{'actual_specialized_polynomial':str(G),'actual_J_plus_one_correction':str(Q),'actual_full_original_backmap_product':str(full)}
 units=[];urecs=[];records=[];outputs=[]
 for i,F in enumerate(U):
  G,r=specialize(F);r['actual_original_unit_index']=i;units.append(G);urecs.append(r)
 assert all(units);a.units=units
 for i,F in enumerate(P):
  G,r=specialize(F);before=G;removed=a.o;factors=[]
  for j,H in enumerate(units):
   if H.is_constant():continue
   while G:
    Q,R=divmod(G,H)
    if R:break
    G=a.bound(Q);removed=mul(removed,H);factors.append(j)
  assert a.unit(removed);assert mul(removed,G)==before;outputs.append(G);r.update(actual_original_phase_source_index=i,actual_removed_closed_unit_indices=factors,actual_removed_known_closed_AS_unit=str(removed),actual_primitive_closed_phase_source=str(G));records.append(r)
 phase=refs+sum(len(g.to_dict())for g in P+U+units+outputs)+sum(len(fmpq_mpoly(r['actual_J_plus_one_correction'],a.C).to_dict())for r in records+urecs);assert phase<=100000
 return finish(a,st,{'actual_five_primitive_closed_phase_polynomials':list(map(str,outputs)),'actual_known_closed_AS_unit_factors':list(map(str,units)),'actual_original_source_specialization_positive_backmaps':records,'actual_original_unit_specialization_positive_backmaps':urecs,'actual_reference_terms':refs,'actual_full_phase_terms':phase,'logical_bridge':'The adopted258 actual five phase equations are specialized to the genuine closed condition j+1=0. Every original polynomial and every adopted unit is checked by a full positive J+1 correction graph. Cleared unit images are nonzero at all actual closed AS points. Only exact products of these actual unit images are removed; no k coefficient is imposed separately and no unknown Norm is inverted.'})

def literal_unit(source,fixed):
 st=time.monotonic();signal.alarm(120);a=working();A,J,T,V,K=a.C.gens();P=[a.bound(fmpq_mpoly(s,a.C))for s in source['actual_five_primitive_closed_phase_polynomials']];U=[a.bound(fmpq_mpoly(s,a.C))for s in source['actual_known_closed_AS_unit_factors']];W=[a.bound(fmpq_mpoly(s,a.C))for s in fixed['actual_literal_five_QQ_weights']];assert len(W)==5;assert fixed['actual_known_unit_target_factor_indices']==[10,11];target=a.pmul(U[10],U[11]);assert str(target)==fixed['actual_known_closed_AS_unit_target'];full=a.z;refs=len(target.to_dict())
 for w,F in zip(W,P):
  R=a.pmul(w,F);refs+=len(R.to_dict());full=a.bound(full+R)
 f=K*K+2*K-1;q,r=divmod(full-target,f);a.bound(q);assert not r,'closed j+1 unit identity failed';corr=a.pmul(q,f);refs+=len(corr.to_dict());assert full==a.bound(target+corr);inp=sum(len(g.to_dict())for g in P+W+[target]);phase=refs+inp+sum(len(g.to_dict())for g in[full,q,corr]);assert phase<=100000
 _,changed=divmod(a.bound(full+P[0]-target),f);assert changed==P[0]and changed
 return finish(a,st,{'actual_five_closed_phase_sources':list(map(str,P)),'actual_literal_five_QQ_weights':list(map(str,W)),'actual_known_closed_AS_unit_target':str(target),'actual_known_unit_target_factor_indices':[10,11],'actual_full_unreduced_sum':str(full),'actual_k_minpoly_correction':str(q),'actual_reference_terms':refs,'actual_input_terms':inp,'actual_full_phase_terms':phase,'actual_changed_literal_weight_rejected':True,'closed_j_plus_one_zero_original_AS_empty':True,'logical_bridge':'Target=(t+1)*R2 at j=-1 is a product of adopted actual closed AS units; the five fresh primitive sources vanish there. The literal full original-k2 identity excludes the whole closed AS part. Only after exclusion j+1 is an actual unit on the entire current H0 AS domain.'})

def original_unit_graphs():
 st=time.monotonic();signal.alarm(120);c=make_closed();a=c.a;n,s,r,l,k=a.C.gens();jn=a.bound(-(s-r*r));jd=a.pmul(r,s-1);sp=a.bound(s+r);g=a.pmul(r-1,sp);assert a.bound(jn+jd)==g
 for F in[r,s,s-1,r-1]:assert c.unit(F)
 trace_num=a.bound(s*s+r*r+2*s*r);square=a.pmul(sp,sp);assert trace_num==square;trace_den=a.pmul(s,r);assert c.unit(trace_den)
 b=working();A,J,T,V,K=b.C.gens();Q=b.bound(J*J+A*J+1);en=b.bound(b.pmul(A,Q)-J*(A*A-4));plus=b.bound(en+2*Q);right=b.pmul(A+2,b.bound((J+1)**2));assert plus==right
 phase=sum(len(F.to_dict())for F in[jn,jd,sp,g,trace_num,square,trace_den])+sum(len(F.to_dict())for F in[Q,en,plus,right]);assert phase<=100000
 out=finish(a,st,{'actual_original_j_numerator':str(jn),'actual_original_j_denominator':str(jd),'actual_original_j_plus_one_numerator':str(g),'actual_original_s_plus_r':str(sp),'actual_original_e_plus_two_numerator':str(trace_num),'actual_original_e_plus_two_denominator':str(trace_den),'actual_parent_e_plus_two_numerator':str(plus),'actual_parent_e_plus_two_known_unit_factorization':str(right),'actual_parent_Q':str(Q),'actual_parent_native_products':b.products,'actual_parent_native_maxbits':b.maxbits,'actual_full_phase_terms':phase,'actual_s_plus_r_and_true_trace_e_plus_two_are_global_current_AS_units':True,'logical_bridge':'Adopted258 gives j=-(s-r2)/(r(s-1)) and e=s/r+r/s. The full identity jnum+jden=(r-1)(s+r) has known-unit r,s-1,r-1 factors; thus the newly proved j+1 unit forces s+r a unit. The square identity (s+r)^2=sr(e+2) and Q(e+2)=(a+2)(j+1)^2 give the true trace unit without any conjugate Norm assumption.'});return out
