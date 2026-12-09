"""All-closed h-zero AS exclusion at A=+/-1 from original cubics.

Every source is returned to actual n/r/ell/k and the original phase basis.
The first fourteen quadratic remainders are multiplied by physical b;
the other fourteen are true X actions modulo the original monic X quadric.
"""
import hashlib,json,signal,time
from flint import fmpq_mpoly
from first_I_reflected_regular_points import archive
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient,finish
from first_I_diagonal_qplus_h_zero_reference_Z_constant_unit import matched_source
from verify_first_I_diagonal_qplus_h_zero_Z_unit import CERT as BASE238
INPUT='research_inputs/first_I_diagonal_qplus_h_zero_A_pm_one_all15_true_X_sixteen_positive_QQ_cubic_unit_weights.json.gz'


def matched_original_source(previous239):
 assert previous239['E_is_AS_unit_on_entire_original_qplus_h_zero_AS_domain'];p=archive(BASE238);assert hashlib.sha256(json.dumps(p,sort_keys=True,separators=(',',':')).encode()).hexdigest()==previous239['fresh238_whole_closed_Z_zero_AS_empty_and_global_h_zero_Z_unit_sha256'];return matched_source(p)


def closed_A_pm_one_original_all15(previous239):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();old=matched_original_source(previous239)
 def sr2(P):
  data={}
  for m,q in P.to_dict().items():
   key=(int(m[0]),0,2*int(m[1])+int(m[2]),int(m[3]),int(m[4]));data[key]=data.get(key,0)+q
  Q=a.bound(a.C.from_dict(data));quotient,rem=divmod(a.bound(P-Q),s-r*r);assert not rem;assert a.bound(a.pmul(quotient,s-r*r)+Q)==P;return Q,str(quotient)
 originalJ=a.bound(r*n*n+((r+1)*l-r*r-4*r-1)*n+l*l-3*(r+1)*l+3*(r*r+r+1));J,_=sr2(originalJ);H,_=sr2(a.bound((s-r)*(s-r*r)+s*r*l));assert H==r**3*l;E,_=sr2(a.bound(r*(s-r)*n+r*(s-1)*l-(s-r)*(r*r+r+1)));K=a.bound(r*n+(r+1)*l-r*r-r-1);assert E==a.pmul(r*(r-1),K);a.units=[n,n-1,n+1,n-3,r,r-1,r+1,r*r+1,l,J];O=[];maps=[]
 for row in old['fresh_true_general_phase_h_zero_all15_binary_source']['actual_h_zero_necessary_frame']:
  rr=[];record=[]
  for encoded in row:
   P,D=a.decode(encoded);PN,PQ=sr2(P);DN,DQ=sr2(D);F=c.norm((PN,DN));a.unit(F[1]);rr.append(F);record.append({'actual_numerator_closed_graph_quotient':PQ,'actual_denominator_closed_graph_quotient':DQ})
  assert sum(len(F[0].to_dict())for F in rr)<=100000;O.append(rr);maps.append(record)
 baseunit=c.unit
 def safeunit(P):
  if P and any(int(m[2])+int(m[3])>50 for m in P.to_dict()):return False
  return baseunit(P)
 c.unit=safeunit;R,W,rank,piv,owners=c.gauss(O);assert rank==1 and piv==[4]and owners==list(range(15))
 for i in range(15):
  for j in range(5):
   value=a.Z
   for h in range(15):value=c.add(value,c.mul(W[i][h],O[h][j]))
   assert not c.sub(value,R[i][j])[0]
 return finish(a,st,{'actual_closed_known_AS_parameter_units':list(map(str,a.units)),'actual_closed_J':str(J),'actual_closed_H':str(H),'actual_closed_E_from_global239':str(E),'actual_closed_K_unit_from_E_over_r_r_minus_one':str(K),'actual_all15_positive_closed_s_r_squared_graphs':maps,'actual_all15_closed_original_Q_frame':[[a.encode(F)for F in row]for row in O],'actual_all15_closed_monic_X_remainder_frame':[[a.encode(F)for F in row]for row in R],'actual_all15_positive_original_closed_unit_pivot_weights':[[a.encode(F)for F in row]for row in W],'all75_original_closed_positive_monic_X_coefficient_backmaps_native_exact':True,'actual_closed_unit_pivots':piv,'physical_closed_condition':'s=r²meansu²=u²A²,andupunit=>A²=1=>A=±1inchar0. ConverselybothA=±1covered. u=±r, henceoriginaluregularitygivesr/r±1/r²+1units. Actualmonomialcollisionsundergrapharesummedandall150numerator/denominatorpositivegraphmapschecked. Hclosed=r³lunit; Eclosed=r(r-1)K, soKASunitfrom239onh0ONLY. Noκstoragealias/nonnativeuencoding.'})


def original_true_X_cubic_source(source,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();E=a.bound(fmpq_mpoly(source['actual_closed_E_from_global239'],a.C));a.units=[fmpq_mpoly(t,a.C)for t in source['actual_closed_known_AS_parameter_units']]+[E];O=[[a.decode(F)for F in row]for row in source['actual_all15_closed_monic_X_remainder_frame']];assert O[0][4]==a.O and not O[0][1][0]and not O[0][3][0];q0,q1=O[0][0],O[0][2];R=[];owners=[]
 for i,row in enumerate(O[1:],1):assert not row[4][0];R.append(row[:4]);owners.append(['actual_original_Q_after_closed_monic_X',i])
 quadmons=[(0,0,2),(0,1,1),(1,0,1),(1,1,0)];refmons=[(0,0,2),(1,0,1),(2,0,0)];cubemons=[(0,0,3),(0,1,2),(1,0,2),(1,1,1),(2,0,1),(2,1,0)];reference=[q0,q1,a.O]
 for i,(c0,cY,cX,cXY)in enumerate(R[:14],1):
  rr=[a.neg(c.mul(q0,cX)),a.neg(c.mul(q0,cXY)),c.sub(c0,c.mul(q1,cX)),c.sub(cY,c.mul(q1,cXY))];actual={}
  for mon,F in zip(quadmons,[c0,cY,cX,cXY]):actual[(mon[0]+1,mon[1],mon[2])]=F
  for lm,weight in [((0,0,1),cX),((0,1,0),cXY)]:
   for qm,F in zip(refmons,reference):
    mon=tuple(x+y for x,y in zip(lm,qm));actual[mon]=c.sub(actual.get(mon,a.Z),c.mul(weight,F))
  for mon,F in zip(cubemons,rr+[a.Z,a.Z]):assert not c.sub(actual.get(mon,a.Z),F)[0]
  assert sum(len(F[0].to_dict())for F in rr)<=100000;R.append(rr);owners.append(['actual_phase_X_action_mod_original_monic_X',i])
 rows=[];scales=[]
 for row in R:
  rr,ww=c.normalize(row,[a.O]);assert all(F[1]==a.o for F in rr);rows.append([F[0]for F in rr]);scales.append(ww[0])
 cols=[]
 for j in range(4):
  G=a.z
  for row in rows:
   for d in range(2):G=G.gcd(coefficient(a,row[j],4,d))
  U=a.o
  for F in a.units:
   while G and not G.is_constant()and not G%F:G=a.bound(G//F);U=a.pmul(U,F)
  a.unit(U);cols.append(U)
  for row in rows:row[j]=a.bound(row[j]//U)
 for i in range(28):
  for j in range(4):assert not c.sub(a.poly(a.pmul(rows[i][j],cols[j])),c.mul(scales[i],R[i][j]))[0]
 selected=fixed['actual_selected_twenty_eight_source_indices'];assert selected==[0,1,2,3,4,5,7,9,14,15,16,17,18,19,21,23];texts=[[str(F)for F in rows[i]]for i in selected];assert texts==fixed['expected_sixteen_four_component_source'];assert cols[0]==r+1
 return finish(a,st,{'actual_common_homogeneous_cubic_phase_basis_X_Y_b':list(map(list,cubemons[:4])),'actual_reference_monic_X_quadratic_b2_Xb_X2':list(map(a.encode,reference)),'actual_twenty_eight_source_owners':owners,'actual_twenty_eight_four_component_polynomial_source':[[str(F)for F in row]for row in rows],'actual_twenty_eight_known_row_unit_scales':list(map(a.encode,scales)),'actual_four_known_column_unit_scales':list(map(str,cols)),'actual_selected_twenty_eight_source_indices':selected,'actual_sixteen_four_component_polynomial_source':texts,'all84_true_X_action_original_cubic_coefficients_native_exact':True,'all112_original_row_and_column_unit_backmaps_native_exact':True,'logical_bridge':'AllrowsinCOMMONhomogeneouscubicbasis[b³,b²Y,Xb²,XbY]. First14areb*RiwhereRiareactualquadraticremainders; second14areX*Ri-(ciX*b+ciXY*Y)*originalmonicQ0. All6cubiccoefficientseachXactionnativecheckedincludingtwoX²b/X²Yzeros. Thusall28areORIGINALpositivecubicnecessities. Normalizeonlyknownrow/columnASunitsandverifyall112originalcoefficientmaps. ColumnunitsrestoredBEFOREphaseinterpretation; selecting16literalrowsdropsnocoverageclaimandneedsNOunknownminorinverse.'})


def sixteen_positive_unit_and_global_s_minus_r_squared(source,cubic,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();a.units=[fmpq_mpoly(t,a.C)for t in source['actual_closed_known_AS_parameter_units']];K=a.bound(fmpq_mpoly(source['actual_closed_K_unit_from_E_over_r_r_minus_one'],a.C));a.units.append(K);J=a.bound(fmpq_mpoly(source['actual_closed_J'],a.C));T=a.bound(fmpq_mpoly(fixed['expected_positive_known_parameter_unit_target'],a.C));assert T==a.bound(r*(r-1)**2*(r+1)**4*l*J*K);a.unit(T);P=[[a.bound(fmpq_mpoly(t,a.C))for t in row]for row in cubic['actual_sixteen_four_component_polynomial_source']];W=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['literal_sixteen_positive_QQ_parameter_weights']];Q=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['literal_four_full_actual_k_minpoly_corrections']];assert len(W)==16 and len(Q)==4
 for F in W:assert all(not m[1]and m[0]+m[3]<=2 and m[2]<=64 and m[4]<=1 for m in F.to_dict())
 assert sum(len(F.to_dict())for F in W)<=100000
 for j in range(4):
  full=a.z
  for i in range(16):full=a.bound(full+a.pmul(W[i],P[i][j]))
  target=T if j==0 else a.z;assert a.bound(a.pmul(c.f,Q[j])+target)==full
 U=a.bound(fmpq_mpoly(cubic['actual_four_known_column_unit_scales'][0],a.C));a.unit(U);restored=a.pmul(U,T);a.unit(restored)
 return finish(a,st,{'actual_sixteen_literal_positive_QQ_parameter_weights':list(map(str,W)),'actual_four_full_actual_k_minpoly_corrections':list(map(str,Q)),'actual_positive_known_parameter_unit_target_in_normalized_first_column':str(T),'actual_restored_original_cubic_b3_unit_target':str(restored),'all4_full_QQ_actual_k_quadratic_positive_unit_coefficient_identities_native_exact':True,'all_closed_original_h_zero_s_equals_r_squared_AS_empty':True,'s_minus_r_squared_is_AS_unit_on_entire_original_qplus_h_zero_AS_domain':True,'A_minus_one_and_A_plus_one_are_AS_units_on_entire_qplus_h_zero_AS_domain':True,'logical_bridge':'Full4actualQQidentitiesΣWiPij=fQj+delta_j0*T, actualκfullk²keptbeforecorrection. T=r(r-1)²(r+1)^4*l*J*KprovedASunit; Kunitfrom239Eclosed=r(r-1)K, nounknownnorm. Restorecolumn0U0=r+1=>positiveORIGINALcubicunit*(physicalb³). Alloriginal28cubicnecessitiesvanishandphysicalbASunit230, contradictionALLclosedA=±1/h0. Thus s-r²ASunitthroughwholeh0ONLY. Since s-r²=u²(1-A²)anduunit, bothA±1ASunitsonh0. Noentireh0ASempty/generalhunit/ASsufficiency/fullAS4claim.'})
