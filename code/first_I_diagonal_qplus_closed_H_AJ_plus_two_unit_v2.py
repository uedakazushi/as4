"""Closed s=-r2 exclusion and actual aj+2 / true trace c+2 units."""
import signal,time
from flint import fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,finish
from first_I_diagonal_qplus_closed_H_original_parent_arithmetic import make_closed
INPUT='research_inputs/first_I_diagonal_qplus_closed_H_AJ_plus_two_closed_five_literal_QQ_unit_weights.json.gz'
def working():
 a=arithmetic(('a','j','t','v','k'));base=a.bound
 def bound(P):
  P=base(P);assert all(2*m[0]+3*m[1]+4*m[2]+2*m[3]<=100 for m in P.to_dict());return P
 a.bound=bound;return a

def closed_sources(previous):
 st=time.monotonic();signal.alarm(120);a=working();A,J,T,V,K=a.C.gens();H=a.bound(A*J+2);src=previous['fresh_five_actual_rational_parent_inverse_phase_equations_early_known_unit_positive_backmaps'];P=[a.bound(fmpq_mpoly(s,a.C))for s in src['actual_five_primitive_rational_parent_phase_polynomials']];U=[a.bound(fmpq_mpoly(s,a.C))for s in src['actual_known_AS_unit_factors']];refs=0;pmul=a.pmul
 def mul(F,G):
  nonlocal refs
  R=pmul(F,G);refs+=len(R.to_dict());assert refs<=100000;return R
 a.pmul=mul
 def specialize(F):
  d=int(F.degrees()[0]);dd={}
  for m,q in F.to_dict().items():
   ea,ej,et,ev,ek=map(int,m);lab=(0,ej+d-ea,et,ev,ek);dd[lab]=dd.get(lab,0)+q*(-2)**ea
  G=a.bound(a.C.from_dict(dd));cleared=mul(J**d,F);Q,R=divmod(cleared-G,H);a.bound(Q);assert not R;full=mul(H,Q);assert a.bound(G+full)==cleared
  return G,{'actual_j_denominator_power':d,'actual_specialized_cleared_polynomial':str(G),'actual_AJ_plus_two_correction':str(Q),'actual_original_cleared_source':str(cleared),'actual_full_original_backmap_product':str(full)}
 units=[];urecs=[];records=[];outputs=[]
 for i,F in enumerate(U):
  G,r=specialize(F);r['actual_original_unit_index']=i;units.append(G);urecs.append(r)
 assert all(units);a.units=[g for g in units if not g.is_constant()]
 for i,F in enumerate(P):
  G,r=specialize(F);before=G;removed=a.o;factors=[]
  for j,FU in enumerate(units):
   if FU.is_constant():continue
   while G:
    Q,R=divmod(G,FU)
    if R:break
    G=a.bound(Q);removed=mul(removed,FU);factors.append(j)
  assert a.unit(removed);assert mul(removed,G)==before;outputs.append(G);r.update(actual_original_phase_source_index=i,actual_removed_closed_unit_indices=factors,actual_removed_known_closed_AS_unit=str(removed),actual_primitive_closed_phase_source=str(G));records.append(r)
 phase=refs+sum(len(g.to_dict())for g in P+U+units+outputs)+sum(len(fmpq_mpoly(r['actual_AJ_plus_two_correction'],a.C).to_dict())for r in records+urecs);assert phase<=100000
 return finish(a,st,{'actual_closed_boundary_equation':str(H),'actual_five_primitive_closed_phase_polynomials':list(map(str,outputs)),'actual_known_closed_AS_unit_factors':list(map(str,units)),'actual_original_source_specialization_positive_backmaps':records,'actual_original_unit_specialization_positive_backmaps':urecs,'actual_reference_terms':refs,'actual_full_phase_terms':phase,'logical_bridge':'On the genuine closed condition a*j+2=0, adopted j unit gives a=-2/j. For every adopted phase source and every adopted actual unit, check j^d*F-F(-2/j)*j^d=(a*j+2)*Q as a full polynomial identity. Clear only powers of the known j unit and remove only exact products of actual cleared unit images. No branch or original k conjugate is lost and no parent Norm is inverted.'})

def literal_unit(source,fixed):
 st=time.monotonic();signal.alarm(120);a=working();A,J,T,V,K=a.C.gens();P=[a.bound(fmpq_mpoly(s,a.C))for s in source['actual_five_primitive_closed_phase_polynomials']];U=[a.bound(fmpq_mpoly(s,a.C))for s in source['actual_known_closed_AS_unit_factors']];W=[a.bound(fmpq_mpoly(s,a.C))for s in fixed['actual_literal_five_QQ_weights']];assert len(W)==5;assert fixed['actual_known_unit_target_factor_indices']==[6,10,10,18]
 t2=a.pmul(U[10],U[10]);jt=a.pmul(U[6],t2);target=a.pmul(jt,U[18]);assert target==(J-1)*(T+1)**2*(V+1);assert str(target)==fixed['actual_known_closed_AS_unit_target'];full=a.z;refs=sum(len(g.to_dict())for g in[t2,jt,target])
 for w,F in zip(W,P):
  R=a.pmul(w,F);refs+=len(R.to_dict());full=a.bound(full+R)
 f=K*K+2*K-1;q,r=divmod(full-target,f);a.bound(q);assert not r,'closed aj+2 unit identity failed';corr=a.pmul(q,f);refs+=len(corr.to_dict());assert full==a.bound(target+corr);inp=sum(len(g.to_dict())for g in P+W+[target]);phase=refs+inp+sum(len(g.to_dict())for g in[full,q,corr]);assert phase<=100000
 _,changed=divmod(a.bound(full+P[0]-target),f);assert changed==P[0]and changed
 return finish(a,st,{'actual_five_closed_phase_sources':list(map(str,P)),'actual_literal_five_QQ_weights':list(map(str,W)),'actual_known_closed_AS_unit_target':str(target),'actual_known_unit_target_factor_indices':[6,10,10,18],'actual_full_unreduced_sum':str(full),'actual_k_minpoly_correction':str(q),'actual_reference_terms':refs,'actual_input_terms':inp,'actual_full_phase_terms':phase,'actual_changed_literal_weight_rejected':True,'closed_AJ_plus_two_zero_original_AS_empty':True,'logical_bridge':'Target=(j-1)*(t+1)^2*(v+1) is an adopted actual ASunit. All five fresh primitive sources vanish on a*j+2=0. Their literal QQ full original-k2 sum equals this unit modulo f, excluding that entire closed part. Only after exclusion a*j+2 is a new actual global current ASunit.'})

def original_unit_graphs():
 st=time.monotonic();signal.alarm(120);c=make_closed();a=c.a;n,s,r,l,k=a.C.gens();an=a.bound(r*r+1);ad=r;jn=a.bound(-(s-r*r));jd=a.pmul(r,s-1);den=a.pmul(ad,jd);left=a.bound(a.pmul(an,jn)+2*den);sp=a.bound(s+r*r);right=a.pmul(r*r-1,sp);assert left==right
 for F in[r,s,s-1,r-1,r+1]:assert c.unit(F)
 trnum=a.bound(s*s+r**4+2*s*r*r);square=a.pmul(sp,sp);assert trnum==square;trden=a.pmul(s,r*r);assert c.unit(trden)
 b=working();A,J,T,V,K=b.C.gens();Q=b.bound(J*J+A*J+1);plus=b.bound(4*Q+b.pmul(J*J,A*A-4));right_parent=b.pmul(A*J+2,A*J+2);assert plus==right_parent
 phase=sum(len(F.to_dict())for F in[an,ad,jn,jd,den,left,sp,right,trnum,square,trden])+sum(len(F.to_dict())for F in[Q,plus,right_parent]);assert phase<=100000
 return finish(a,st,{'actual_original_AJ_plus_two_numerator':str(left),'actual_original_AJ_plus_two_denominator':str(den),'actual_original_AJ_plus_two_known_unit_factorization':str(right),'actual_original_s_plus_r_squared':str(sp),'actual_original_c_plus_two_numerator':str(trnum),'actual_original_c_plus_two_denominator':str(trden),'actual_parent_c_plus_two_numerator':str(plus),'actual_parent_c_plus_two_known_unit_factorization':str(right_parent),'actual_parent_Q':str(Q),'actual_parent_native_products':b.products,'actual_parent_native_maxbits':b.maxbits,'actual_full_phase_terms':phase,'actual_s_plus_r_squared_and_true_trace_c_plus_two_are_global_current_AS_units':True,'logical_bridge':'Adopted258 gives a=(r2+1)/r, j=-(s-r2)/(r(s-1)), c=s/r2+r2/s. The full identity aj+2=(r2-1)(s+r2)/(r2(s-1)) has known-unit r,s-1,r+-1 factors. Thus the newly proved aj+2 unit forces s+r2 nonzero. Full squares sr2(c+2)=(s+r2)^2 and Q(c+2)=(aj+2)^2 give the true trace unit c+2, without an unknown conjugate Norm assumption.'})
