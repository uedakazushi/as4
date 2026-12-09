"""All-closed exclusion of Z=2X+b=0 on the original qplus h-zero domain."""
import signal,time
from flint import fmpq,fmpq_mpoly
from first_I_reflected_regular_points import archive
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_qplus_h_zero_r_equals_s_and_monic_n import matched234
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient,finish
from verify_first_I_diagonal_qplus_h_zero_r_equals_s_and_monic_n import CERT as BASE236
INPUT='research_inputs/first_I_diagonal_qplus_h_zero_closed_Z_zero_two_unit_linear_graphs_three_positive_H_unit_weights.json.gz'


def matched_original_h_zero(previous237):
 previous=archive(BASE236);import hashlib,json
 assert hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest()==previous237['fresh236_whole_monic_n_six_and_total_fibre_twelve_sha256'];parent=next(p for p in previous['pinned_inputs']if p.startswith('certificates/'));p235=archive(parent);assert hashlib.sha256(json.dumps(p235,sort_keys=True,separators=(',',':')).encode()).hexdigest()==previous['fresh235_whole_global_Y_graph_and_all_closed_phase_length_two_sha256'];return matched234(p235)


def closed_Z_zero_n_graph_source(previous237):
 st=time.monotonic();signal.alarm(120);old=matched_original_h_zero(previous237);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();H=a.bound((s-r)*(s-r*r)+s*r*l);J=a.bound(r*n*n+((r+1)*l-r*r-4*r-1)*n+l*l-3*(r+1)*l+3*(r*r+r+1));a.units=[s,s-1,s+1,r,r-1,l,H,s-r];O=[[a.decode(F)for F in row]for row in old['fresh_true_general_phase_h_zero_all15_binary_source']['actual_h_zero_necessary_frame']];half=a.poly(a.C.constant(fmpq(-1,2)));Z=[]
 for row in O:
  constant=c.add(c.add(row[0],c.mul(half,row[2])),c.mul(c.mul(half,half),row[4]));leading=c.add(row[1],c.mul(half,row[3]));Z.append([constant,leading])
 assert not Z[0][1][0];ngraph=a.norm((r*r+r+1)*(s-r)-r*l*(s-1),r*(s-r));LC=c.norm((coefficient(a,Z[0][0][0],0,1),Z[0][0][1]));assert c.unit(LC[0]);a.unit(LC[1]);assert not c.sub(Z[0][0],c.mul(LC,c.sub(a.poly(n),ngraph)))[0]
 def subpoly(P):
  out=a.Z
  for j in range(max(0,int(P.degrees()[0]))+1):
   v=a.poly(coefficient(a,P,0,j))
   for _ in range(j):v=c.mul(v,ngraph)
   out=c.add(out,v)
  return out
 def sub(F):
  P=subpoly(F[0]);D=subpoly(F[1]);assert not any(m[4]for m in D[0].to_dict());return c.norm((a.pmul(P[0],D[1]),a.pmul(P[1],D[0])))
 Jnew=sub(a.poly(J));a.unit(Jnew[1]);assert Jnew==a.norm(a.bound(l*(r-1)**2*H),a.bound(r*(s-r)**2));a.units.append(Jnew[0]);nunits=[]
 for P in [n,n-1,n+1,n-3]:V=sub(a.poly(P));a.unit(V[1]);a.units.append(V[0]);nunits.append(a.encode(V))
 R=[];scales=[]
 for row in Z:
  rr=[sub(F)for F in row];assert sum(len(F[0].to_dict())for F in rr)<=100000
  for F in rr:a.unit(F[1])
  normalized,weights=c.normalize(rr,[a.O]);assert all(F[1]==a.o for F in normalized)
  for F,G in zip(rr,normalized):assert not c.sub(c.mul(F,weights[0]),G)[0]
  R.append(normalized);scales.append(a.encode(weights[0]))
 baseunit=c.unit
 def safeunit(P):
  if P and any(2*int(m[1])+int(m[2])+int(m[3])>50 for m in P.to_dict()):return False
  return baseunit(P)
 c.unit=safeunit;RR,W,rank,piv,owners=c.gauss(R);assert rank==1 and piv==[1]and owners==[1,0]+list(range(2,15))
 for i in range(15):
  for j in range(2):
   v=a.Z
   for h in range(15):v=c.add(v,c.mul(W[i][h],R[h][j]))
   assert not c.sub(v,RR[i][j])[0]
 return finish(a,st,{'actual_known_closed_AS_parameter_units':list(map(str,a.units)),'actual_closed_Z_zero_X_over_b':'-1/2','actual_original_all15_closed_Z_zero_b2_bY_source':[[a.encode(F)for F in row]for row in Z],'actual_reference_n_linear_known_unit_coefficient':a.encode(LC),'actual_unique_original_n_graph':a.encode(ngraph),'actual_J_on_n_graph':a.encode(Jnew),'actual_n_domain_unit_images':nunits,'actual_all15_known_unit_normalized_n_graph_source':[[a.encode(F)for F in row]for row in R],'actual_all15_known_unit_row_scales':scales,'actual_all15_unit_Y_pivot_frame':[[a.encode(F)for F in row]for row in RR],'actual_all15_positive_Y_elimination_weights':[[a.encode(F)for F in row]for row in W],'all30_original_positive_Y_elimination_coefficients_native_exact':True,'actual_Y_pivot_owner_order':owners,'logical_bridge':'OnZ=2X+b=0withphysicalbunit,X=-b/2. OriginalQ10referencebecomesLC*(n-ngraph)b²withLCprovedASunitbyactualκconstantnormandknownr/s-rfactors. Thusactualnunique. Jgraph=l(r-1)²H/[r(s-r)²]unitonlyfromalreadyprovedh0units. All15originalquadricsbecomeb*(A*b+B*Y); originalbASunitgiveslinearnecessities. OneactualYunitpivotandall30positiveoriginalcoefficientbackmapsleave14scalarnecessities. Nounknownminor/Norminverse.'})


def closed_Z_zero_ell_graph_and_H_unit_source(source,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();a.units=[fmpq_mpoly(t,a.C)for t in source['actual_known_closed_AS_parameter_units']];R=[[a.decode(F)for F in row]for row in source['actual_all15_unit_Y_pivot_frame']];F=R[10][0];assert not R[10][1][0]and F[0].degrees()[3]==1;LC=a.norm(coefficient(a,F[0],3,1),F[1]);iv=c.inv(LC);L=c.mul(a.neg(a.norm(coefficient(a,F[0],3,0),F[1])),iv);assert not c.sub(F,c.mul(LC,c.sub(a.poly(l),L)))[0]
 def subpoly(P):
  out=a.Z
  for j in range(max(0,int(P.degrees()[3]))+1):
   V=a.poly(coefficient(a,P,3,j))
   for _ in range(j):V=c.mul(V,L)
   out=c.add(out,V)
  return out
 def sub(F):
  P=subpoly(F[0]);Q=subpoly(F[1]);assert not any(m[4]for m in Q[0].to_dict());return c.norm((a.pmul(P[0],Q[1]),a.pmul(P[1],Q[0])))
 baseunits=[s,s-1,s+1,r,r-1,s-r];a.units=baseunits;units=[];unitimages=[]
 for text in source['actual_known_closed_AS_parameter_units']:
  V=sub(a.poly(fmpq_mpoly(text,a.C)));a.unit(V[1]);units.append(V[0]);unitimages.append(a.encode(V))
 a.units=baseunits+units;selected=fixed['actual_selected_gauss_scalar_row_indices'];assert selected==[3,5,12];polys=[];records=[]
 for i in selected:
  assert not R[i][1][0];V=sub(R[i][0]);a.unit(V[1]);row,ww=c.normalize([V],[a.O]);assert row[0][1]==a.o;P=row[0][0];assert c.mul(V,ww[0])==a.poly(P);polys.append(P);records.append({'actual_gauss_scalar_row':i,'actual_substituted_scalar_fraction':a.encode(V),'actual_known_unit_normalization':a.encode(ww[0])})
 assert list(map(str,polys))==fixed['expected_three_pure_s_r_scalar_sources'];H=a.bound((s-r)*(s-r*r)+s*r*l);Hgraph=sub(a.poly(H));a.unit(Hgraph[1]);T=a.bound(fmpq_mpoly(fixed['expected_actual_H_graph_unit_target'],a.C));assert Hgraph[0]==a.pmul(s,T);assert units[6]==Hgraph[0]
 for P in polys+[T]:assert not any(m[0]or m[3]for m in P.to_dict())
 return finish(a,st,{'actual_ell_linear_known_unit_coefficient':a.encode(LC),'actual_unique_ell_graph':a.encode(L),'actual_original_closed_AS_unit_images_after_ell_graph':unitimages,'actual_three_selected_original_scalar_records':records,'actual_three_selected_pure_s_r_scalar_sources':list(map(str,polys)),'actual_H_after_ell_graph':a.encode(Hgraph),'actual_H_graph_known_AS_unit_target':str(T),'actual_H_graph_target_multiplier':str(s),'all_selected_original_scalar_and_H_graph_backmaps_native_exact':True,'logical_bridge':'Actualresidualrow10iselllinearwithκnumericLCfactor2k-1ofconstantnorm1,andknowns/r/s-1units. Henceellgraphunique, fullLC*(ell-L)identitychecked. Actualselectedrows3/5/12afterellgraphrestoreonlyprovedunitmultipliers. Hgraph=s*T/knownunitdenominator. OriginalHunit234andsunitimplyTASunitonthisclosedbranch; NormTnotassumedunit/inverted. kconjugatesallretained.'})


def closed_Z_zero_positive_H_contradiction(source,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;P=[a.bound(fmpq_mpoly(t,a.C))for t in source['actual_three_selected_pure_s_r_scalar_sources']];W=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['literal_three_positive_QQ_weights']];T=a.bound(fmpq_mpoly(source['actual_H_graph_known_AS_unit_target'],a.C));Q=a.bound(fmpq_mpoly(fixed['literal_full_actual_k_minpoly_correction'],a.C));assert len(W)==3 and all(all(not m[0]and not m[1]and not m[2]and not m[3]and m[4]<=1 for m in V.to_dict())for V in W);full=a.z
 for F,V in zip(P,W):full=a.bound(full+a.pmul(F,V))
 assert a.bound(a.pmul(c.f,Q)+T)==full
 return finish(a,st,{'actual_three_literal_positive_QQ_k_constant_weights':list(map(str,W)),'actual_full_positive_sum_before_k_reduction':str(full),'actual_full_k_minpoly_correction':str(Q),'actual_positive_original_H_parameter_unit_target':str(T),'full_native_original_k_quadratic_positive_unit_identity_exact':True,'all_closed_original_h_zero_Z_zero_AS_empty':True,'Z_equals_2X_plus_b_is_AS_unit_on_entire_original_qplus_h_zero_AS_domain':True,'logical_bridge':'Threeactualoriginalscalarnecessitiesvanish; literalthreeQQκlinearCONSTANTweightsfullexpandedQQidentityΣWiPi=T+fQ. Sourcek1timesweightk1keptasactualk2beforecorrection. TisprovedASunitfromactualHgraph, soallclosedZ0/h0ASempty. ThusZ=2X+bASunitthroughentireoriginalh0ONLY. Previous237Jcovariancepreservesthisbranchanditscomplement. NoNormT/unknownminorinverse, noASsufficiency/allh0emptyclaim.'})
