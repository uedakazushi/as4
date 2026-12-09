"""Exclude the original reference Z-quadratic constant-term zero locus on h=0."""
import hashlib,json,signal,time
from flint import fmpq,fmpq_mpoly
from first_I_reflected_regular_points import archive
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient,finish
from first_I_diagonal_qplus_h_zero_Z_unit import matched_original_h_zero
from verify_first_I_diagonal_qplus_actual_J_h_covariance import CERT as BASE237
INPUT='research_inputs/first_I_diagonal_qplus_h_zero_reference_Z_constant_zero_four_positive_QQ_unit_weights.json.gz'


def matched_source(previous238):
 p=archive(BASE237);assert hashlib.sha256(json.dumps(p,sort_keys=True,separators=(',',':')).encode()).hexdigest()==previous238['fresh237_whole_actual_J_h_covariance_and_reflected_n_five_sha256'];assert previous238['Z_equals_2X_plus_b_is_AS_unit_on_entire_original_qplus_h_zero_AS_domain'];return matched_original_h_zero(p)


def closed_reference_constant_zero_original_source(previous238,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();H=a.bound((s-r)*(s-r*r)+s*r*l);a.units=[s,s-1,s+1,r,r-1,s-r,l,H];N=a.norm((r*r+r+1)*(s-r)-r*l*(s-1),r*(s-r));E=a.bound(r*(s-r)*n+r*(s-1)*l-(s-r)*(r*r+r+1));assert c.sub(a.poly(n),N)==a.norm(E,r*(s-r));old=matched_source(previous238);O=[[a.decode(F)for F in row]for row in old['fresh_true_general_phase_h_zero_all15_binary_source']['actual_h_zero_necessary_frame']];half=a.poly(a.C.constant(fmpq(1,2)));quarter=a.poly(a.C.constant(fmpq(1,4)));ref=O[0];refZ=[c.add(c.sub(ref[0],c.mul(half,ref[2])),c.mul(quarter,ref[4])),c.mul(half,c.sub(ref[2],ref[4])),c.mul(quarter,ref[4])];assert not c.sub(refZ[0],a.poly(a.bound(-(k-2)*r*r*E/4)))[0];assert refZ[2]==a.poly(a.bound(-(s-1)*H/4))
 def subnpoly(P):
  out=a.Z
  for j in range(max(0,int(P.degrees()[0]))+1):
   V=a.poly(coefficient(a,P,0,j))
   for _ in range(j):V=c.mul(V,N)
   out=c.add(out,V)
  return out
 def subn(F):
  P=subnpoly(F[0]);Q=subnpoly(F[1]);assert not any(m[4]for m in Q[0].to_dict());V=c.norm((a.pmul(P[0],Q[1]),a.pmul(P[1],Q[0])));a.unit(V[1]);return V
 ref_closed=list(map(subn,refZ));assert not ref_closed[0][0];assert c.unit(ref_closed[2][0]);a.unit(ref_closed[2][1]);Zg=c.mul(a.neg(ref_closed[1]),c.inv(ref_closed[2]));expected=c.norm((-a.pmul((k+2)*s*r*r,l*(r-1)),a.bound((s-r)*H)));assert Zg==expected;assert c.unit(Zg[0]);a.unit(Zg[1]);Xg=c.mul(c.sub(Zg,a.O),a.norm(a.o,a.C.constant(2)))
 for P in [n,n-1,n+1,n-3]:V=subn(a.poly(P));a.unit(V[1]);a.units.append(V[0])
 R=[];rowunits=[]
 for row in O:
  q=list(map(subn,row));constant=c.add(c.add(q[0],c.mul(Xg,q[2])),c.mul(c.mul(Xg,Xg),q[4]));leading=c.add(q[1],c.mul(Xg,q[3]));original=[constant,leading];rr,ww=c.normalize(original,[a.O]);assert sum(len(F[0].to_dict())for F in rr)<=100000
  for F,G in zip(original,rr):assert not c.sub(c.mul(F,ww[0]),G)[0]
  R.append(rr);rowunits.append(a.encode(ww[0]))
 assert all(not F[0]for F in R[0]);baseunit=c.unit
 def safeunit(P):
  if P and any(2*int(m[1])+int(m[2])+int(m[3])>50 for m in P.to_dict()):return False
  return baseunit(P)
 c.unit=safeunit;RR,W,rank,piv,owners=c.gauss(R);assert rank==1 and piv==[1]and owners==[4,1,2,3,0]+list(range(5,15))
 for i in range(15):
  for j in range(2):
   out=a.Z
   for h in range(15):out=c.add(out,c.mul(W[i][h],R[h][j]))
   assert not c.sub(out,RR[i][j])[0]
 selected=fixed['actual_selected_gauss_rows'];assert selected==[1,2,3,10];P=[]
 for i in selected:assert not RR[i][1][0]and RR[i][0][1]==a.o;P.append(RR[i][0][0])
 assert list(map(str,P))==fixed['expected_four_original_scalar_sources']
 return finish(a,st,{'actual_reference_constant_parameter_polynomial_E':str(E),'actual_global_reference_Z_quadric_b2_Zb_Z2':list(map(a.encode,refZ)),'actual_closed_E_zero_n_graph':a.encode(N),'actual_closed_E_zero_Z_graph_using_proved_Z_AS_unit':a.encode(Zg),'actual_closed_E_zero_X_graph':a.encode(Xg),'actual_closed_known_AS_parameter_units':list(map(str,a.units)),'actual_all15_n_Z_graph_linear_Y_source':[[a.encode(F)for F in row]for row in R],'actual_known_row_unit_scales':rowunits,'actual_all15_positive_Y_elimination_weights':[[a.encode(F)for F in row]for row in W],'actual_all15_Y_elimination_frame':[[a.encode(F)for F in row]for row in RR],'all30_original_positive_Y_elimination_backmaps_native_exact':True,'actual_selected_gauss_scalar_rows':selected,'actual_four_original_polynomial_scalar_necessities':list(map(str,P)),'logical_bridge':'E=0isactualparentclosedconditionequivalentton=Nbecauseprovedr(s-r)unit. FulloriginalQ10inZhasconstant-(k-2)r²E/4andZ²coefficient-(s-1)H/4unit. OnE0itfactorsZ*(q2Z+q1b); fresh238ZASunitimpliesZ/b=-q1/q2=-(k+2)sr²l(r-1)/[(s-r)H], knownunit. All15originalquadricsmappedthroughactualn/Xgraphswithonlyproveddenominatorsbecomeb*(A*b+B*Y). OneactualYunitpivotplusall30positiveoriginalmapsgiveselectedfourpolynomialscalarnecessities. Nounknownnorm/leadingminorinverse.'})


def closed_reference_constant_positive_unit_and_global_E(source,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();a.units=[fmpq_mpoly(t,a.C)for t in source['actual_closed_known_AS_parameter_units']];P=[a.bound(fmpq_mpoly(t,a.C))for t in source['actual_four_original_polynomial_scalar_necessities']];W=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['literal_four_positive_QQ_weights']];T=a.bound(fmpq_mpoly(fixed['expected_positive_known_parameter_unit_target'],a.C));Q=a.bound(fmpq_mpoly(fixed['literal_full_actual_k_minpoly_correction'],a.C));H=a.bound((s-r)*(s-r*r)+s*r*l);assert T==a.bound(l*(s-1)*(s-r)*H*H);a.unit(T);assert len(W)==4 and all(F.degrees()[4]<=1 for F in W);full=a.z
 for F,V in zip(P,W):full=a.bound(full+a.pmul(F,V))
 assert a.bound(a.pmul(c.f,Q)+T)==full;E=a.bound(fmpq_mpoly(source['actual_reference_constant_parameter_polynomial_E'],a.C));a.units.append(E);ref=[a.decode(F)for F in source['actual_global_reference_Z_quadric_b2_Zb_Z2']];assert c.unit(ref[2][0]);a.unit(ref[2][1]);iv=c.inv(ref[2]);q=c.mul(ref[0],iv);p=c.mul(ref[1],iv);assert c.unit(q[0]);a.unit(q[1]);iq=c.inv(q);inverse_coefficients=[a.neg(c.mul(p,iq)),a.neg(iq)];identity=[c.mul(q,iq),c.add(c.mul(p,iq),inverse_coefficients[0]),c.add(iq,inverse_coefficients[1])];assert identity==[a.O,a.Z,a.Z]
 return finish(a,st,{'actual_literal_four_positive_QQ_parameter_weights':list(map(str,W)),'actual_full_positive_sum_before_k_reduction':str(full),'actual_full_k_minpoly_correction':str(Q),'actual_positive_known_parameter_unit_target':str(T),'all_full_actual_k_quadratic_positive_unit_coefficients_native_exact':True,'all_closed_original_h_zero_E_zero_AS_empty':True,'E_is_AS_unit_on_entire_original_qplus_h_zero_AS_domain':True,'actual_global_monic_Z_quadratic_b2_Zb_Z2':[a.encode(q),a.encode(p),a.encode(a.O)],'actual_global_Z_inverse_coefficients_one_Z':list(map(a.encode,inverse_coefficients)),'actual_Z_inverse_positive_reference_quadratic_backmap_all3_coefficients_native_exact':True,'logical_bridge':'Literal4QQκlinearweightsandsourceκ1givefullκ²positiveidentityΣWiPi=T+fQ,T=l(s-1)(s-r)H²alreadyprovedASunit. HenceentireclosedE0h0ASempty, EASunitthroughwholeh0ONLY. GlobalQ10ZquadraticbecomesmonicZ²+pZb+qb²withq=(k-2)r²E/[(s-1)H]provedASunit. OnlyafterEunitproofinvertq; itsnormhasprovedE²parameterfactorandconstantκnorm7, nounknownnormassumption. ExplicitZinverse=-(Z+pb)/qonb1reference, all3positivecoefficientsZ*inverse+(monicquad)/q=b²nativeexact. Referencefree2containsZinverse; originalnecessaryschemeaquotient, noASsufficiency/flatness/allh0emptyclaim.'})
