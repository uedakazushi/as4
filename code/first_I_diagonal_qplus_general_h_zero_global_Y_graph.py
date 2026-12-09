"""Three actual leading minors give global Y, XY graphs on qplus h=0.

The original necessary phase scheme is a quotient of a monic degree-two
algebra over the proved parameter-unit ring, including every closed fibre.
"""
import signal,time
from flint import fmpq_mpoly
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_qplus_general_h_zero_H_unit import general_units
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient,finish
INPUT='research_inputs/first_I_diagonal_general_qplus_h_zero_three_actual_leading_Y_minors_positive_QQ_unit_weights.json.gz'


def leading_source(previous,fixed):
 st=time.monotonic();signal.alarm(120);assert previous['H_is_AS_unit_on_entire_original_qplus_h_zero_AS_domain'];c=Closed();a=c.a;n,s,r,l,k=a.C.gens();general_units(c);H=a.bound((s-r)*(s-r*r)+s*r*l);a.units.append(H);O=[[a.decode(F)for F in row]for row in previous['fresh_true_general_phase_h_zero_all15_binary_source']['actual_h_zero_necessary_frame']];rows=[];rowunits=[]
 for row in O[1:]:
  rr,ww=c.normalize([row[1],row[3]],[a.O]);assert all(F[1]==a.o for F in rr);rows.append(rr);rowunits.append(ww[0])
 original=[row[:]for row in rows];cols=[]
 for j in range(2):
  G=a.z
  for row in rows:
   for e in range(2):G=G.gcd(coefficient(a,row[j][0],4,e))
  U=a.o
  for F in a.units:
   while G and not G.is_constant()and not G%F:G=G//F;U=a.pmul(U,F)
  a.unit(U);cols.append(U)
  for row in rows:row[j]=a.poly(a.bound(row[j][0]//U))
 for i,row in enumerate(rows):
  for j,F in enumerate(row):
   assert not c.sub(c.mul(F,a.poly(cols[j])),original[i][j])[0]
   assert not c.sub(original[i][j],c.mul(rowunits[i],O[i+1][1 if j==0 else 3]))[0]
 minors=[];scalars=[];scales=[];pairs=fixed['expected_three_original_leading_Y_row_pairs'];assert pairs==[[1,10],[1,4],[4,10]]
 for pair,encoded,text in zip(pairs,fixed['literal_three_known_unit_scalar_to_minor_scales'],fixed['expected_three_primitive_true_k_minor_scalars']):
  i,j=[h-1 for h in pair];D=c.sub(c.mul(rows[i][0],rows[j][1]),c.mul(rows[j][0],rows[i][1]));scale=a.decode(encoded);assert c.unit(scale[0]);a.unit(scale[1]);P=c.mul(D,c.inv(scale));assert P[1]==a.o;assert str(P[0])==text;assert not c.sub(D,c.mul(scale,P))[0];minors.append(D);scalars.append(P[0]);scales.append(scale)
 return finish(a,st,{'actual_known_AS_parameter_units':list(map(str,a.units)),'actual_original_leading_Y_rows_bY_XY':[[a.encode(row[1]),a.encode(row[3])]for row in O[1:]],'actual_normalized_leading_Y_matrix_14_by_2':[[a.encode(F)for F in row]for row in rows],'actual_known_row_unit_scales':list(map(a.encode,rowunits)),'actual_known_column_unit_scales':list(map(str,cols)),'all28_original_row_and_column_known_unit_backmaps_native_exact':True,'actual_three_original_leading_Y_row_pairs':pairs,'actual_three_original_leading_Y_minors':list(map(a.encode,minors)),'actual_three_known_unit_scalar_to_minor_scales':list(map(a.encode,scales)),'actual_three_primitive_true_k_minor_scalars':list(map(str,scalars)),'all_three_full_original_minor_unit_backmaps_native_exact':True,'H_unit_used_ONLY_after_fresh234_entire_h_zero_exclusion':True})


def three_positive_unit(source,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();J=general_units(c);H=a.bound((s-r)*(s-r*r)+s*r*l);a.units.append(H);P=[a.bound(fmpq_mpoly(t,a.C))for t in source['actual_three_primitive_true_k_minor_scalars']];W=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['literal_three_positive_QQ_parameter_weights']];Q=a.bound(fmpq_mpoly(fixed['literal_full_actual_k_minpoly_correction_quotient'],a.C));assert len(P)==len(W)==3 and all(V.degrees()[4]<=1 for V in P+W);T=a.pmul((s-1)**3,a.pmul(J,a.pmul(H,H)));a.unit(T);assert str(T)==fixed['expected_positive_known_parameter_unit_target'];full=a.z
 for wi,pi in zip(W,P):full=a.bound(full+a.pmul(wi,pi))
 assert full==a.bound(a.pmul(Q,c.f)+T)
 return finish(a,st,{'actual_three_literal_positive_QQ_parameter_weights':list(map(str,W)),'actual_full_actual_k_minpoly_correction_quotient':str(Q),'actual_positive_known_parameter_unit_target':str(T),'actual_parameter_unit_factorization':'(s-1)^3*J*H^2','full_original_k_squared_polynomial_identity_native_exact':True,'normalized_leading_Y_matrix_rank_two_at_every_closed_proved_parameter_unit_point':True,'logical_bridge':'FullQQsumWiPi=T+fQ, actualk1weights*actualk1sources fullyexpandedk2. EachPi differsfromoneactual2minorONLYbyaverifiedknownparameterunitandconstanttruekfieldunit. Tunitonentireh0byfresh234HunitandglobalJ/s-1units. Thusactualminoridealcontains1intheprovedworkingring, soallclosedrank2; notmerelygeneric.'})


def global_Y_graph(previous,source,unit):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();general_units(c);H=a.bound((s-r)*(s-r*r)+s*r*l);a.units.append(H);M=[[a.decode(F)for F in row]for row in source['actual_normalized_leading_Y_matrix_14_by_2']];rowunits=list(map(a.decode,source['actual_known_row_unit_scales']));cols=[a.poly(fmpq_mpoly(t,a.C))for t in source['actual_known_column_unit_scales']];D=list(map(a.decode,source['actual_three_original_leading_Y_minors']));scales=list(map(a.decode,source['actual_three_known_unit_scalar_to_minor_scales']));T=a.poly(fmpq_mpoly(unit['actual_positive_known_parameter_unit_target'],a.C));W=[a.poly(fmpq_mpoly(t,a.C))for t in unit['actual_three_literal_positive_QQ_parameter_weights']];C=[[a.Z]*14 for _ in range(2)];adjugate=[];check=a.Z
 for pair,di,scale,wi in zip(source['actual_three_original_leading_Y_row_pairs'],D,scales,W):
  i,j=[h-1 for h in pair];eta=c.mul(wi,c.inv(c.mul(T,scale)));check=c.add(check,c.mul(eta,di));C[0][i]=c.add(C[0][i],c.mul(eta,M[j][1]));C[0][j]=c.sub(C[0][j],c.mul(eta,M[i][1]));C[1][i]=c.sub(C[1][i],c.mul(eta,M[j][0]));C[1][j]=c.add(C[1][j],c.mul(eta,M[i][0]));adjugate.append(a.encode(eta))
 assert check==a.O
 for i in range(2):
  for j in range(2):
   V=a.Z
   for h in range(14):V=c.add(V,c.mul(C[i][h],M[h][j]))
   assert not c.sub(V,a.O if i==j else a.Z)[0]
 A=[[c.mul(c.mul(F,rowunits[h]),c.inv(cols[j]))for h,F in enumerate(C[j])]for j in range(2)];original=[[a.decode(F)for F in row]for row in source['actual_original_leading_Y_rows_bY_XY']]
 for i in range(2):
  for j in range(2):
   V=a.Z
   for h in range(14):V=c.add(V,c.mul(A[i][h],original[h][j]))
   assert not c.sub(V,a.O if i==j else a.Z)[0]
 chart=previous['fresh_entire_h_zero_H_AS_unit_original_monic_X_quadratic_and_Y_linear_chart'];rest=[[a.decode(F)for F in row]for row in chart['actual_all15_Y_linear_necessity_rows_b2_bY_Xb_XY']];E=[]
 for i in range(2):
  row=[]
  for j in range(4):
   V=a.Z
   for h in range(14):V=c.add(V,c.mul(A[i][h],rest[h+1][j]))
   row.append(V)
  E.append(row)
 assert E[0][1]==a.O and E[0][3]==a.Z and E[1][1]==a.Z and E[1][3]==a.O;assert sum(len(F[0].to_dict())for row in E for F in row)<=100000
 for row in A+E:
  for F in row:a.unit(F[1])
 return finish(a,st,{'actual_three_positive_minor_adjugate_weights':adjugate,'actual_normalized_leading_Y_positive_left_inverse_2_by_14':[[a.encode(F)for F in row]for row in C],'all4_normalized_leading_Y_left_inverse_coefficients_native_exact':True,'actual_original_leading_Y_positive_left_inverse_2_by_14':[[a.encode(F)for F in row]for row in A],'all4_original_leading_Y_left_inverse_coefficients_native_exact':True,'actual_positive_original_Y_and_XY_graph_rows_b2_bY_Xb_XY':[[a.encode(F)for F in row]for row in E],'all8_positive_original_Q_graph_coefficients_native_exact':True,'actual_normalized_Y_graph':'Y=-g1*X-g0 withg0=E[0,0],g1=E[0,2]; E[0]is bY+g0b²+g1Xb andbphysicalASunit.','actual_retained_monic_X_quadratic':chart['actual_monic_X_quadratic_b2_bY_Xb_XY_X2'],'actual_base_ring':'QQ[n,s,r,l,k]/(k²+2k-1) localizedonlyat n,n±1,n-3,s,s±1,r,r-1,l,J,H. Physicalb=1normalization.','necessary_phase_scheme_is_quotient_of_reference_free_two_algebra':True,'every_closed_fixed_parent_necessary_phase_scheme_fibre_length_at_most_two':True,'all_Y_and_original_phase_coordinates_unique_for_each_normalized_X':True,'scheme_surjection_logic':'Fresh234monicX²+pX+qispositiveoriginalQnecessity. CurrentE0/b givesactualYgraph byonlyprovedparameterunitsandphysicalbASunit. ThereforeR[X]/monicX²surjectsontoR[X,Y]/original15Q,h0,b1 idealviarootXandYgraph. Referencesourcefree2byactualmonicquadratic, originalquotientneednotbefree/flat/nonempty. AnycommutativebasechangeoverRpreservespositiveidentities; everyclosedfibrelength<=2includingnonreducedfibres. NotASsufficiency/fullh0ASempty.'})
