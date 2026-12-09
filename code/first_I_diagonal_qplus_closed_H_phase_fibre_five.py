"""Original closed-H phase quintics and unit leading ideal give fibre length <=5."""
import signal,time
from flint import fmpq_mpoly,fmpq
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import finish

def leading_unit_and_fibre_bound(quintics,previous):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens()
 N1=a.bound(n*s*r-s*s-s*r-r*r);N2=a.bound(n*s*r*r-s*s-s*r*r-r**4)
 a.units=[n,n-1,n+1,n-3,s,s-1,s+1,r,r-1,s-r,s-r*r,N1,N2]
 source=previous['fresh_closed_t_minus_two_actual_J_X_b_graphs_original_all15_early_actual_n_scalar_source'];unit=previous['fresh_full_k2_fourteen_literal_QQ_positive_parent_unit_identity']
 maps=quintics['actual_all14_positive_leading_maps_to_fixed245_sources'];assert len(maps)==14
 P=[a.bound(fmpq_mpoly(t,a.C))for t in source['actual_fourteen_parent_scalar_sources']]
 W=[a.bound(fmpq_mpoly(t,a.C))for t in unit['actual_fourteen_literal_QQ_weights']]
 full=a.z;terms=0
 for j,(rec,pi,wi)in enumerate(zip(maps,P,W)):
  assert rec['actual_fixed245_source_index']==j and rec['actual_original_owner']==source['actual_original_positive_source_owners'][j]
  assert a.decode(rec['actual_quintic_leading'])==a.poly(pi)
  V=a.pmul(wi,pi);terms+=len(V.to_dict());assert terms<=100000;full=a.bound(full+V)
 T=a.bound(fmpq_mpoly(unit['actual_positive_AS_unit_target'],a.C));a.unit(T)
 Q,R=divmod(full-T,c.f);assert not R;assert a.bound(a.pmul(Q,c.f)+T)==full
 assert terms+quintics['actual_all15_quintic_total_parent_fraction_terms']<=100000
 return finish(a,st,{'actual_fifteen_positive_quintic_degrees_at_most':5,'actual_fourteen_quintic_leading_coefficients':list(map(str,P)),
  'actual_fourteen_literal_positive_leading_weights':list(map(str,W)),
  'actual_full_k2_leading_unit_identity':str(full),'actual_full_minpoly_correction':str(Q),
  'actual_positive_parent_AS_unit_target':str(T),'actual_full_leading_reference_terms':terms,
  'all_closed_H_zero_fixed_s_r_n_k_original_necessary_phase_scheme_length_at_most_five':True,
  'logical_bridge':'All15genuinewphasepolynomialsdegree<=5,explicitpositiveoriginalrowmaps,parentunitdenominatorsonly; all14leadingcoefficientsequalnative245sourcesafterexplicitknownunitrowscales. Fullk²literalweightsLCidentity=T+fQ,TparentASunit. AtEVERYclosedparentvaluewithallASgates,Tnonzero,soatleastoneof14LCnonzero. Chooseitsquintic,divideNONZEROfieldscalaratthatfixedparent; k[w]/Iquotientofdegree5monicpolynomialquotient. Localizingw(w-1)(w+1)andfurtherquotientcannotincreasethefinitevector-spacedimension. FullnormalizedphasehasuniqueX/Y/bgraphs=>scheme-theoreticlength<=5includingnilpotents. NoindividualLCgloballyASunit, noNormofunknownASunit, noASsufficiency/relativeflatness/globalfinitenessclaimed. UnneededexpandedweightedquinticlowercoefficientsNOTclaimed; directfullweightedreferenceexpansionexceeded100kandwasstopped/preserved. Thisproofusesactual15boundedquinticsandthebounded14LCidentityonly; noκaliases, noextendedcap.'})

def positive_quintic_rows(previous):
 st=time.monotonic();signal.alarm(120);prev=previous
 assert prev['t_plus_two_AS_unit_on_entire_closed_H_zero_original_AS_domain']
 src=prev['fresh_closed_t_minus_two_actual_J_X_b_graphs_original_all15_early_actual_n_scalar_source']
 c=Closed();a=c.a;n,s,r,l,k=a.C.gens();D=s-r;D0=s-r*r;N1=a.bound(n*s*r-s*s-s*r-r*r);N2=a.bound(n*s*r*r-s*s-s*r*r-r**4);S=s+1
 a.units=[n,n-1,n+1,n-3,s,s-1,s+1,r,r-1,D,D0,N1,N2]
 def audit(P):
     assert all(0<=int(j)<=100 for j in P)
     assert sum(len(F[0].to_dict())+len(F[1].to_dict())for F in P.values())<=100000
     for F in P.values():a.unit(F[1])
     return{j:F for j,F in P.items()if F[0]}
 def add(P,Q):
     out=dict(P)
     for j,F in Q.items():out[j]=c.add(out.get(j,a.Z),F)
     return audit(out)
 def mul(P,Q):
     out={}
     for i,F in P.items():
         for j,G in Q.items():out[i+j]=c.add(out.get(i+j,a.Z),c.mul(F,G))
     return audit(out)
 def scale(P,F):return audit({j:c.mul(G,F)for j,G in P.items()})
 def power(P,e):
     ans={0:a.O}
     for _ in range(e):ans=mul(ans,P)
     return ans
 minus={0:a.O,1:a.poly(-a.o)};plus={0:a.O,1:a.O}
 A=a.bound((s-1)*(N1+(r-1)*D0));den=a.bound(D*N1);a.unit(den)
 xn={0:a.norm(S*r*A,den),1:a.norm(S*(r*A-(r+1)*D*N1),den),2:a.poly(-S*(r-1))}
 bn={1:a.poly(2*S)}
 assert a.neg(xn[2])==a.decode(src['actual_closed_t_minus_two_X_graph'])
 assert bn[1]==a.decode(src['actual_closed_t_minus_two_b_graph'])
 mons=list(map(tuple,src['actual_original_all15_closed_H_quadratic_phase_monomials']));O=[[a.decode(F)for F in row]for row in src['actual_original_all15_closed_H_quadratic_source']]
 assert all(min(m)>=0 and sum(m)<=2 for m in mons)
 assert all(not F[0]or m[1]<=1 for row in O for m,F in zip(mons,row))
 assert all(not m[3]for row in O for F in row for P in F for m in P.to_dict())
 anchor=O[0];CY=anchor[mons.index((0,1,0))];a.unit(CY[0]);a.unit(CY[1]);CYinv=a.norm(CY[1],CY[0])
 assert not anchor[mons.index((2,0,0))][0]
 yn={}
 for mo,F in zip(mons,anchor):
     ex,ey,eb=mo
     if ey or not F[0]:continue
     assert 1-ex>=0 and 2-ex-eb>=0
     term=mul(mul(power(xn,ex),power(bn,eb)),mul(power(minus,1-ex),power(plus,2-ex-eb)))
     yn=add(yn,scale(term,F))
 yn=scale(yn,a.neg(CYinv));assert max(yn)<=3
 assert not c.sub(a.neg(yn.get(3,a.Z)),a.decode(src['actual_original_Y_graph']))[0]
 print('PASS_TRUE_W_PHASE_X_B_Y_POLYNOMIAL_NUMERATORS_AND_INFINITY_GRAPHS',a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
 # Directly check the compact actual J reference after the phase substitution.
 T0=a.poly(r*n-r*r-r-1);T=c.sub(T0,a.norm(D*D0,s));E=a.norm(D*N1,s);lg=a.norm(-D*D0,s*r)
 A0=c.mul(a.poly(r*(s-1)*S*S),T)
 A1=c.mul(a.poly(S/2),c.sub(c.mul(a.poly(r*r+2*r-(2*r+1)*s),T),c.mul(a.poly(r*(r*r-1)),lg)))
 jref=scale(mul(minus,power(plus,2)),A0)
 jref=add(jref,scale(mul(bn,mul(minus,plus)),A1))
 jref=add(jref,scale(mul(mul(bn,bn),minus),c.mul(E,a.poly(a.o/2))))
 jref=add(jref,scale(mul(xn,bn),E))
 jref=add(jref,scale(mul(xn,plus),c.mul(E,a.poly(-S))))
 assert not jref
 rows=[];scales={rec['actual_original_row']:a.decode(rec['actual_positive_phase_graph_unit_scale'])for rec in src['actual_all15_positive_phase_graph_records']}
 owners=src['actual_original_positive_source_owners'];numeric=src['actual_numeric_source_scales'];ownerloc={i:j for j,i in enumerate(owners)};all_terms=0;LC=[]
 for i,row in enumerate(O):
     P={}
     for mo,F in zip(mons,row):
         if not F[0]:continue
         ex,ey,eb=mo;em=2-ex-ey;ep=3-ex-2*ey-eb;assert min(em,ep)>=0
         term=mul(mul(mul(power(xn,ex),power(yn,ey)),power(bn,eb)),mul(power(minus,em),power(plus,ep)))
         P=add(P,scale(term,F))
     assert not P or max(P)<=5
     if i in ownerloc:
         j=ownerloc[i]
         sigma=c.mul(scales[i],a.poly(a.C.constant(1)/fmpq(numeric[j])))
         a.unit(sigma[0]);a.unit(sigma[1]);P=scale(P,sigma)
         expected=a.poly(a.bound(fmpq_mpoly(src['actual_fourteen_parent_scalar_sources'][j],a.C)))
         assert not c.sub(P.get(5,a.Z),expected)[0];LC.append({'actual_original_owner':i,'actual_fixed245_source_index':j,'actual_known_unit_lift_scale':a.encode(sigma),'actual_quintic_leading':a.encode(P.get(5,a.Z))})
     count=sum(len(F[0].to_dict())+len(F[1].to_dict())for F in P.values());all_terms+=count;assert all_terms<=100000
     rows.append([[j,a.encode(F)]for j,F in sorted(P.items())]);print('TRUE_W_QUINTIC_POSITIVE_ROW',i,'DEGREE',max(P)if P else-1,'TERMS',count,'SUM',all_terms,a.products,time.monotonic()-st,flush=True)
 assert len(LC)==14
 return finish(a,st,{'status':'ORIGINAL15_POSITIVE_QUINTIC_ROWS_AND_ALL14_ACTUAL_LEADING_MAPS_NATIVE_EXACT','actual_phase_w':'w=b/(2*(s+1)-b)=t/(t+2); w,w-1,w+1 ASunits from245','actual_X_numerator_parent_fraction_coefficients':[[j,a.encode(F)]for j,F in sorted(xn.items())],'actual_X_phase_denominator':'(1-w)*(1+w)','actual_b_numerator_coefficients':[[j,a.encode(F)]for j,F in sorted(bn.items())],'actual_b_phase_denominator':'1+w','actual_Y_numerator_parent_fraction_coefficients':[[j,a.encode(F)]for j,F in sorted(yn.items())],'actual_Y_phase_denominator':'(1-w)*(1+w)^2','actual_common_phase_clear':'(1-w)^2*(1+w)^3, monic degree5','actual_original_all15_positive_quintic_rows':rows,'actual_all14_positive_leading_maps_to_fixed245_sources':LC,'actual_all15_quintic_total_parent_fraction_terms':all_terms,'actual_positive_quintic_leading_maps_only':True,'native_products':a.products,'native_maxdegrees':a.maxdegrees,'native_maxbits':a.maxbits,'seconds':time.monotonic()-st})
