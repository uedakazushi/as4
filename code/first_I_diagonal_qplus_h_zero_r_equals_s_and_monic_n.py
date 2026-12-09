"""Closed r=s exclusion on qplus h=0 and a true monic n-six relation.

All sources are rebuilt from a fresh fixed 235 replay. No unknown leading
minor or norm is inverted. All k products remain actual native polynomials.
"""
import hashlib,itertools,json,signal,time
from flint import fmpq_mpoly
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_qplus_general_h_zero_H_unit import general_units
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient,finish
from first_I_reflected_regular_points import archive
BASE234='certificates/first_I_diagonal_general_qplus_h_zero_closed_H_AS_empty_positive_thirteen_linear_weights_global_h_zero_H_AS_unit_monic_X_quadratic.json.gz'
INPUT='research_inputs/first_I_diagonal_qplus_h_zero_closed_r_equals_s_seven_QQ_unit_weights_three_n_leading_weights_monic_six.json.gz'


def matched234(previous):
 assert previous['all_closed_fixed_parent_necessary_phase_scheme_fibre_length_at_most_two'];old=archive(BASE234);assert hashlib.sha256(json.dumps(old,sort_keys=True,separators=(',',':')).encode()).hexdigest()==previous['fresh234_whole_general_qplus_h_zero_H_unit_monic_X_source_sha256'];return old


def closed_r_equals_s_source(previous):
 st=time.monotonic();signal.alarm(120);old=matched234(previous);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();J=general_units(c)
 def rs(P):
  D={}
  for mo,q in P.to_dict().items():
   mm=(int(mo[0]),int(mo[1])+int(mo[2]),0,int(mo[3]),int(mo[4]));D[mm]=D.get(mm,0)+q
  return a.bound(a.C.from_dict(D))
 Jc=rs(J);H=rs((s-r)*(s-r*r)+s*r*l);assert H==s*s*l;a.units=[n,n-1,n+1,n-3,s,s-1,s+1,l,Jc];O=[]
 for row in old['fresh_true_general_phase_h_zero_all15_binary_source']['actual_h_zero_necessary_frame']:
  rr=[]
  for encoded in row:
   F=a.decode(encoded);G=c.norm((rs(F[0]),rs(F[1])));a.unit(G[1]);rr.append(G)
  O.append(rr)
 baseunit=c.unit
 def safeunit(P):
  if P and any(2*int(m[1])+int(m[3])>50 for m in P.to_dict()):return False
  return baseunit(P)
 c.unit=safeunit;R,W,rank,piv,owners=c.gauss(O);assert rank==2 and piv==[4,3] and owners==list(range(15))
 for i in range(15):
  for j in range(5):
   V=a.Z
   for h in range(15):
    if W[i][h][0]and O[h][j][0]:V=c.add(V,c.mul(W[i][h],O[h][j]))
   assert not c.sub(V,R[i][j])[0]
 return finish(a,st,{'actual_known_AS_parameter_units':list(map(str,a.units)),'actual_closed_J':str(Jc),'actual_closed_H':str(H),'actual_closed_original_all15_frame_b2_bY_Xb_XY_X2':[[a.encode(F)for F in row]for row in O],'actual_closed_unit_pivot_frame':[[a.encode(F)for F in row]for row in R],'actual_positive_all15_original_closed_weights':[[a.encode(F)for F in row]for row in W],'all75_positive_original_closed_coefficient_backmaps_native_exact':True,'actual_closed_pivots':piv,'actual_closed_owner_order':owners,'physical_closed_condition':'r=s meansuA=u², henceA=u becauseuunit. Substituteactualrmonomialr^jbyactuals^j, n/s/l/kremainactualphysicalparameters. Noκstoragealias.','fresh_matched234_source_reuse_after_fresh235':True})


def closed_linear_source(source,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;a.units=[fmpq_mpoly(t,a.C)for t in source['actual_known_AS_parameter_units']];R=[[a.decode(F)for F in row]for row in source['actual_closed_unit_pivot_frame']];rows=[];rowunits=[]
 for row in R[2:]:
  assert not row[3][0]and not row[4][0];rr,ww=c.normalize(row[:3],[a.O]);assert all(F[1]==a.o for F in rr);rows.append(rr);rowunits.append(ww[0])
 N=[[F[0]for F in row]for row in rows];cols=[]
 for j in range(3):
  G=a.z
  for row in N:
   for e in range(2):G=G.gcd(coefficient(a,row[j],4,e))
  U=a.o
  for F in a.units:
   while G and not G.is_constant()and not G%F:G=G//F;U=a.pmul(U,F)
  a.unit(U);cols.append(U)
  for i,row in enumerate(N):row[j]=a.bound(row[j]//U);assert a.pmul(row[j],U)==rows[i][j][0]
 for i,row in enumerate(N):
  for j,P in enumerate(row):assert not c.sub(a.poly(a.pmul(P,cols[j])),c.mul(rowunits[i],R[i+2][j]))[0]
 selected=fixed['closed_r_equals_s']['selected_original_linear_row_indices'];assert selected==[0,1,2,3,5,6,7];texts=[[str(P)for P in N[i]]for i in selected];assert texts==fixed['closed_r_equals_s']['expected_seven_three_component_source']
 return finish(a,st,{'actual_known_AS_parameter_units':list(map(str,a.units)),'actual_all13_three_component_source':[[str(P)for P in row]for row in N],'actual_selected_seven_three_component_source':texts,'actual_selected_original_linear_row_indices':selected,'actual_known_row_unit_scales':list(map(a.encode,rowunits)),'actual_known_column_unit_scales':list(map(str,cols)),'all39_positive_original_coefficient_column_backmaps_native_exact':True,'logical_bridge':'AfteractualX²/XYunitpivots allremaining13quadricsareb*(A*b+B*Y+C*X). PhysicalbASunit230implies13actuallinearnecessities; sevenretainedsourcesareliteralrows, notfinitepointguesses.'})


def closed_AS_exclusion(source,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();a.units=[fmpq_mpoly(t,a.C)for t in source['actual_known_AS_parameter_units']];rec=fixed['closed_r_equals_s'];P=[[a.bound(fmpq_mpoly(t,a.C))for t in row]for row in source['actual_selected_seven_three_component_source']];W=[a.bound(fmpq_mpoly(t,a.C))for t in rec['literal_seven_positive_QQ_parameter_weights']];Q=[a.bound(fmpq_mpoly(t,a.C))for t in rec['literal_three_full_actual_k_minpoly_corrections']];assert len(W)==7 and len(Q)==3 and all(V.degrees()[4]<=1 for V in W);J=fmpq_mpoly(source['actual_known_AS_parameter_units'][-1],a.C);T=a.bound((s-1)*l*J);assert str(T)==rec['expected_positive_known_parameter_unit_target'];a.unit(T);values=[]
 for j in range(3):
  full=a.z
  for wi,row in zip(W,P):
   if wi and row[j]:full=a.bound(full+a.pmul(wi,row[j]))
  target=T if j==0 else a.z;assert full==a.bound(a.pmul(Q[j],c.f)+target);values.append(full)
 assert sum(len(V.to_dict())for V in values)<=100000
 for t in source['actual_known_column_unit_scales']:a.unit(fmpq_mpoly(t,a.C))
 return finish(a,st,{'actual_seven_literal_positive_QQ_parameter_weights':list(map(str,W)),'actual_three_full_actual_k_minpoly_corrections':list(map(str,Q)),'actual_positive_known_parameter_unit_target':str(T),'actual_parameter_unit_factorization':'(s-1)*l*J_closed_r_equals_s','all3_full_actual_parameter_and_phase_coefficients_native_exact':True,'all_closed_original_h_zero_r_equals_s_AS_empty':True,'r_minus_s_is_AS_unit_on_entire_original_qplus_h_zero_AS_domain':True,'r_minus_s_NOT_declared_AS_unit_outside_h_zero':True,'logical_bridge':'FullQQΣWiCprime_ij=fQj+delta_j,b*T forall3phasecoefficients. Restoreknownunitcolumns androws givespositiveactualoriginalnecessityT*U_b*b. T=(s-1)lJclosed andU_b/physicalballASunits, contradictionALLclosedr=s/h0. Henceonwholeqplush0AS r-s!=0. Allactualkconjugatesretained; neitherfiniteprimesnortruefieldsolveraloneproveexclusion.'})


def selected_positive_binary_scalar_source(previous,exclusion,fixed):
 st=time.monotonic();signal.alarm(120);assert exclusion['r_minus_s_is_AS_unit_on_entire_original_qplus_h_zero_AS_domain'];old=matched234(previous);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();general_units(c);a.units.extend([(s-r)*(s-r*r)+s*r*l,s-r]);src=old['fresh_true_general_phase_h_zero_all15_binary_source'];O=[[a.decode(F)for F in row]for row in src['actual_h_zero_necessary_frame']];tau=list(map(a.decode,src['actual_h_zero_row_known_unit_multipliers']));raw=[[c.mul(F,c.inv(U))for F in row]for row,U in zip(O,tau)];quads=[];qrecords=[]
 for i,sign in[(2,1),(3,-1),(5,1)]:
  row=[c.add(F,c.mul(a.poly(a.C.constant(sign)),G))for F,G in zip(raw[1],raw[i])];assert not row[1][0]and not row[3][0];rr,ww=c.normalize([row[0],row[2],row[4]],[a.O]);assert all(F[1]==a.o for F in rr);quads.append(rr);qrecords.append({'actual_raw_original_rows':[1,i],'actual_second_sign':sign,'actual_known_unit_row_multiplier':a.encode(ww[0])})
 reference=[O[0][0],O[0][2],O[0][4]];assert all(F[1]==a.o for F in reference);Q=[[F[0]for F in row]for row in[reference]+quads]
 def det(M):
  full=a.z;N=len(M)
  for pp in itertools.permutations(range(N)):
   V=a.C.constant((-1)**sum(pp[i]>pp[j]for i in range(N)for j in range(i+1,N)))
   for i,j in enumerate(pp):
    if not M[i][j]:V=a.z;break
    V=a.pmul(V,M[i][j])
   full=a.bound(full+V)
  return full
 records=[];S=[];degrees=[];expected=fixed['monic_n']['selected_original_scalar_records'];assert [r['original_source']for r in expected]==[['actual_binary_three_minor',0,1,3],['actual_binary_three_minor',0,2,3],['actual_four_by_four_binary_Sylvester',0,2]]
 for rec in expected:
  label=rec['original_source']
  if label[0]=='actual_binary_three_minor':M=[Q[j]for j in label[1:]];targetcol=0
  else:
   A,B=[Q[j]for j in label[1:]];M=[[A[2],A[1],A[0],a.z],[a.z,A[2],A[1],A[0]],[B[2],B[1],B[0],a.z],[a.z,B[2],B[1],B[0]]];targetcol=3
  N=len(M);D=det(M);cof=[]
  for i in range(N):cof.append(a.bound((-1)**(i+targetcol)*det([[F for j,F in enumerate(row)if j!=targetcol]for h,row in enumerate(M)if h!=i])))
  for j in range(N):
   full=a.z
   for i in range(N):full=a.bound(full+a.pmul(cof[i],M[i][j]))
   assert full==(D if j==targetcol else a.z)
  quotient,reduced=divmod(D,c.f);assert D==a.bound(a.pmul(quotient,c.f)+reduced);U=a.bound(fmpq_mpoly(rec['known_parameter_unit_scale'],a.C));CK=a.bound(fmpq_mpoly(rec['constant_k_numeric_unit_scale'],a.C));a.unit(U);assert c.unit(CK);assert all(not any(int(v)for v in m[:4])for m in CK.to_dict());primitive=c.mul(a.poly(reduced),c.mul(a.norm(a.o,U),c.inv(a.poly(CK))));assert primitive[1]==a.o;assert str(primitive[0])==rec['expected_primitive_true_k_scalar'];assert not c.sub(a.poly(reduced),c.mul(a.poly(U),c.mul(a.poly(CK),primitive)))[0];degree=int(primitive[0].degrees()[0]);S.append(str(primitive[0]));degrees.append(degree);records.append({'actual_original_source':label,'actual_full_original_k_determinant':str(D),'actual_original_k_minpoly_correction':str(quotient),'actual_positive_constant_component_cofactor_weights':list(map(str,cof)),'actual_constant_component':targetcol,'all_actual_constant_component_cofactor_coefficients_native_exact':True,'actual_known_parameter_unit_scale':str(U),'actual_constant_k_numeric_unit_scale':str(CK),'actual_primitive_true_k_scalar':str(primitive[0]),'actual_n_degree':degree})
 assert degrees==[5,5,6]
 return finish(a,st,{'actual_known_AS_parameter_units':list(map(str,a.units)),'actual_three_simple_positive_binary_quadric_records':qrecords,'actual_original_reference_binary_quadric_b2_Xb_X2':list(map(a.encode,reference)),'actual_three_simple_binary_quadrics_b2_Xb_X2':[[a.encode(F)for F in row]for row in quads],'actual_three_original_positive_scalar_membership_records':records,'actual_three_selected_polynomial_scalar_necessities':S,'actual_three_n_degrees':degrees,'all_full_actual_k_cubic_and_quartic_cofactor_identities_native_exact':True,'positive_scalar_membership_logic':'Actual3x3binarycofactorrowgivesdet*b² inoriginalquadricideal. Actual4x4Sylvestercofactorrowgivesdet*b³ inidealofXQ0,bQ0,XQi,bQi. bphysicalASunit, soallselecteddeterminantsandtheirknownunitnormalizedprimitiveSiareoriginalnecessaryidealmembersintheprovedparameterunitring. Thisretainsnonreducedschemeinformation, notmerelyclosedpoints.'})


def leading_unit_and_monic_n(source,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();a.units=[fmpq_mpoly(t,a.C)for t in source['actual_known_AS_parameter_units']];rec=fixed['monic_n'];S=[a.bound(fmpq_mpoly(t,a.C))for t in source['actual_three_selected_polynomial_scalar_necessities']];degrees=source['actual_three_n_degrees'];scales=list(map(a.decode,rec['literal_three_n_leading_known_unit_scales']));P=[]
 for scalar,degree,scale,text in zip(S,degrees,scales,rec['expected_three_primitive_n_leading_polynomials']):
  assert c.unit(scale[0]);a.unit(scale[1]);assert all(not int(m[0])and not int(m[3])for F in scale for m in F.to_dict());LC=coefficient(a,scalar,0,degree);V=c.mul(a.poly(LC),c.inv(scale));assert V[1]==a.o and str(V[0])==text;assert not c.sub(a.poly(LC),c.mul(scale,V))[0];P.append(V[0])
 W=[a.bound(fmpq_mpoly(t,a.C))for t in rec['literal_three_n_leading_positive_QQ_weights']];Q=a.bound(fmpq_mpoly(rec['literal_n_leading_full_actual_k_minpoly_correction'],a.C));T=a.bound(s*s*r*r*(s-r)**2);assert str(T)==rec['expected_n_leading_known_parameter_unit_target'];a.unit(T);full=a.z
 for wi,pi in zip(W,P):assert wi.degrees()[4]<=1;full=a.bound(full+a.pmul(wi,pi))
 assert full==a.bound(a.pmul(Q,c.f)+T);nu=a.Z;combinations=[]
 for scalar,degree,scale,wi in zip(S,degrees,scales,W):
  weight=c.mul(a.poly(wi),c.inv(c.mul(a.poly(T),scale)));assert all(not int(m[0])and not int(m[3])for F in weight for m in F.to_dict());term=c.mul(weight,a.poly(a.pmul(n**(6-degree),scalar)));nu=c.add(nu,term);combinations.append({'actual_parameter_weight':a.encode(weight),'actual_true_n_multiplier_degree':6-degree})
 assert nu[0].degrees()[0]==6 and all(not int(m[0])and not int(m[3])for m in nu[1].to_dict());assert a.norm(coefficient(a,nu[0],0,6),nu[1])==a.O;a.unit(nu[1]);assert len(nu[0].to_dict())<=100000
 return finish(a,st,{'actual_three_n_leading_known_unit_scales':list(map(a.encode,scales)),'actual_three_primitive_n_leading_polynomials':list(map(str,P)),'actual_three_literal_n_leading_positive_QQ_weights':list(map(str,W)),'actual_n_leading_full_actual_k_minpoly_correction':str(Q),'actual_n_leading_known_parameter_unit_target':str(T),'actual_n_leading_parameter_unit_factorization':'s²*r²*(s-r)²','full_actual_k_squared_n_leading_QQ_unit_identity_native_exact':True,'actual_three_true_n_degree_equalizing_positive_combinations':combinations,'actual_monic_n_six_reference_polynomial':a.encode(nu),'actual_monic_n_six_coefficients_constant_through_degree_six':[a.encode(a.norm(coefficient(a,nu[0],0,j),nu[1]))for j in range(7)],'actual_n_six_leading_coefficient':'1','denominator_has_no_n_or_ell':True,'n_monic_polynomial_has_degree_six_in_actual_original_parameter_n':True,'all_closed_fixed_s_r_ell_k_n_and_normalized_full_phase_fibre_length_at_most_twelve':True,'fibre_length_logic':'EachselectedSiisinactualoriginalh0QidealafterprovedASunitlocalizationbypositivecofactors. RestoringLCunitsandfullQQLCidentitygivesnu=Σlambda_i*n^(6-di)*Si, withlambda_iindependentofn/ell, andactualn6coefficient1. Thusnissatisfiedbyanactualmonicdegree6polynomialatALLh0ASpoints. Atfixeds/r/ell/k, quotientbythismonicpolynomialhasdimension6; furtherlocalizingn,n±1,n-3,J(n)cannotincreasedimensionofafinite-dimensionalcoefficientalgebra. Fresh235monicX²andYgraphaddatmostfactor2, henceoriginalnormalizednecessaryfibrelength<=12includingnonreducedfibres. No globalflatness/freeness/finitepurebaseclaimafterthoseparameterlocalizations.'})
