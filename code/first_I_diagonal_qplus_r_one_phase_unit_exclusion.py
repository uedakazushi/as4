"""Fixed source reconstruction for the entire closed qplus r-one branch.

Uses only a fresh complete 232 replay and its freshly matched 231 source.
H is never added to the working parameter units.
"""
import hashlib,json,signal,time
from flint import fmpq_mpoly
from first_I_reflected_regular_points import archive
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import finish,coefficient
BASE231='certificates/first_I_diagonal_qplus_closed_r_one_h_zero_H_AS_unit_global_positive_phase_graph_and_monic_quadratic_finite_six_fibres.json.gz'

def original_cubic_and_core_quadratic_sources(previous):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;prior=archive(BASE231);assert hashlib.sha256(json.dumps(prior,sort_keys=True,separators=(',',':')).encode()).hexdigest()==previous['fresh231_whole_original_source_H_unit_global_phase_graph_monic_cubic_quadratic_tower_sha256'];h0=prior['fresh_r_one_known_unit_source_and_true_h_zero_phase_maps'];chart=previous['fresh_entire_r_one_qplus_global_h_AS_unit_all15_original_Q_equivalent_two_affine_phase_cubic_chart'];records=chart['actual_all15_positive_original_cubic_records'];mons=sorted({tuple(m)for rr in records for m,F in rr['actual_positive_cubic_h_Qi_minus4s_Li_Q0']});assert len(mons)==10;cubics=[];cubicunits=[];owners=[]
 for rec in records:
  if not rec['actual_positive_cubic_h_Qi_minus4s_Li_Q0']:continue
  dd={tuple(m):a.decode(F)for m,F in rec['actual_positive_cubic_h_Qi_minus4s_Li_Q0']};R,U=c.normalize([dd.get(m,a.Z)for m in mons],[a.O]);assert all(F[1]==a.o for F in R);cubics.append(R);cubicunits.append(a.encode(U[0]));owners.append(rec['owner'])
 HW=[[a.decode(F)for F in row]for row in h0['actual_h_zero_known_unit_row_normalization_weights']];rows=[];extensions=[]
 for i,rec in enumerate(records):
  assert all(not F[0]for j,F in enumerate(HW[i])if j!=i);D=HW[i][i];a.unit(D[0]);a.unit(D[1]);row={tuple(m):c.mul(D,a.decode(F))for m,F in rec['actual_forward_h_phase_original_quadric']};rows.append(row);extensions.append(a.encode(D))
 oldmons=list(map(tuple,h0['actual_phase2_monomials']));oldR=[[a.decode(F)for F in row]for row in h0['actual_h_zero_necessary_frame']]
 for i,row in enumerate(rows):
  for m,F in zip(oldmons,oldR[i]):assert not c.sub(row.get((m[0],0,m[1],m[2]),a.Z),F)[0]
  if i:assert not row.get((0,1,1,0),a.Z)[0]
 LC=[[row.get((1,0,1,0),a.Z),row.get((0,0,1,1),a.Z)]for row in rows];qmons=[(0,0,2),(0,1,1),(0,2,0),(1,0,1),(1,1,0),(2,0,0)];quads=[];qrecords=[]
 for i,K in[(2,-1),(3,1),(5,-1)]:
  assert all(not c.sub(F,c.mul(a.poly(a.C.constant(K)),G))[0]for F,G in zip(LC[i],LC[1]));out={}
  for row,W in[(rows[i],a.O),(rows[1],a.poly(a.C.constant(-K)))]:
   for mo,F in row.items():out[mo]=c.add(out.get(mo,a.Z),c.mul(W,F))
  out={mo:F for mo,F in out.items()if F[0]};assert all(not mo[2]and sum(mo)==2 for mo in out);qq={(mo[0],mo[1],mo[3]):F for mo,F in out.items()};R,U=c.normalize([qq.get(m,a.Z)for m in qmons],[a.O]);assert all(F[1]==a.o for F in R);quads.append(R);qrecords.append({'actual_original_rows':[i,1],'actual_subtract_row1_multiplier':K,'actual_known_row_unit_scale':a.encode(U[0])})
 assert len(cubics)==14 and len(quads)==3
 return finish(a,st,{'actual_cubic_phase_monomials':list(map(list,mons)),'actual_quadratic_phase_monomials':list(map(list,qmons)),'actual_original_positive_cubic_owners':owners,'actual_cubic_known_unit_scales':cubicunits,'actual_fourteen_primitive_original_positive_cubics':[[a.encode(F)for F in row]for row in cubics],'actual_known_unit_h0_diagonal_row_extensions_to_all_h':extensions,'all15_h0_source_backmaps_and_h_independence_of_other_Y_leading_terms':True,'actual_three_pure_quadratic_original_positive_row_difference_records':qrecords,'actual_three_primitive_pure_quadratic_rows':[[a.encode(F)for F in row]for row in quads],'H_NOT_a_working_unit':True,'logical_bridge':'Fresh232matchedwhole231hash provesallretaineddatafresh. 232C_i arepositiveoriginalQ combinations. Onlyknownparameterunitdiagonalh0normalizationextends to fullh; h0backmapsof15rowsandlackofh*x2coefffori>0verified. ActualQ2+Q1,Q3-Q1,Q5+Q1cancelbothx0x2,bx2atALLh andyieldthreepurequadraticsin x0,h,b, normalizedonlybyknownn/s/l/Munits. Hneverassumedunit.'})

def combined_cubic_coefficient_module(source):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;mons=list(map(tuple,source['actual_cubic_phase_monomials']));qmons=list(map(tuple,source['actual_quadratic_phase_monomials']));C=[[a.decode(F)for F in row]for row in source['actual_fourteen_primitive_original_positive_cubics']];Q=[[a.decode(F)for F in row]for row in source['actual_three_primitive_pure_quadratic_rows']];rows=C[:];records=[{'type':'original232positivecubic','row':i}for i in source['actual_original_positive_cubic_owners']]
 for i,row in enumerate(Q):
  for j in range(3):
   out=[a.Z]*10
   for mo,F in zip(qmons,row):mm=list(mo);mm[j]+=1;out[mons.index(tuple(mm))]=F
   rows.append(out);records.append({'type':'originalpositivepurequad_times_actual_phase','row':i,'phase_index':j})
 R=[];scales=[]
 for row in rows:rr,U=c.normalize(row,[a.O]);assert all(F[1]==a.o for F in rr);R.append(rr);scales.append(a.encode(U[0]))
 original=[[F[0]for F in row]for row in R];units=[]
 for j in range(10):
  G=a.z
  for row in R:
   for e in range(2):G=G.gcd(coefficient(a,row[j][0],4,e))
  U=a.o
  for factor in a.units:
   while G and not G.is_constant()and not G%factor:G=G//factor;U=a.pmul(U,factor)
  a.unit(U);units.append(U)
  for i,row in enumerate(R):P=a.bound(row[j][0]//U);assert a.pmul(P,U)==original[i][j];row[j]=a.poly(P)
 assert len(R)==23
 return finish(a,st,{'phase_monomials_x0_h_b':list(map(list,mons)),'actual_source_row_records':records,'actual_known_row_unit_scales':scales,'actual_known_column_unit_scales':list(map(str,units)),'actual_combined_cubic_coefficient_rows':[[str(F[0])for F in row]for row in R],'all230_original_coefficient_column_unit_backmaps_exact':True,'H_NOT_a_working_unit':True,'logical_bridge':'Fourteenpositiveoriginalcubics plusactualthreephaseactions x0/h/b ofthreepositivepurequadratics. Eachrowscaledonlybyknownparameterunit. Commoncolumnunitsarecoefficientbasisrescalings; everyentryrestoredtooriginalrowexactly, notindependentgeometricphasechanges. A unit multipleof h*b² inthismodule restoresa furtherknownparametercolumnunit, soASh/bunitswouldcontradictanexactpositiveidentity.'})

INPUT='research_inputs/first_I_diagonal_qplus_closed_entire_r_one_original_combined_phase_h_b2_positive_QQ_weights_unit_target.json.gz'

def positive_entire_r_one_exclusion(module,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();assert module['actual_combined_cubic_coefficient_rows']==fixed['expected_combined_cubic_coefficient_rows'];assert module['actual_source_row_records']==fixed['expected_source_row_records'];assert module['actual_known_column_unit_scales']==fixed['expected_known_column_unit_scales'];P=[[a.bound(fmpq_mpoly(t,a.C))for t in row]for row in module['actual_combined_cubic_coefficient_rows']];W=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['literal_QQ_parameter_weight_polynomials']];Q=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['literal_all10_full_f_correction_quotients']];assert len(P)==len(W)==23 and len(Q)==10;assert all(V.degrees()[4]<=1 for V in W);T=a.bound((n-1)*s**3*(s-1)**3*(s+1)*l*l*(n+l-3)**2);assert str(T)==fixed['expected_positive_parameter_AS_unit_target'];a.unit(T);phase=fixed['expected_target_phase_column'];assert module['phase_monomials_x0_h_b'][phase]==fixed['expected_target_phase_monomial']==[0,1,2];fulls=[]
 for j in range(10):
  full=a.z
  for wi,row in zip(W,P):
   if wi and row[j]:full=a.bound(full+a.pmul(wi,row[j]))
  target=T if j==phase else a.z;assert full==a.bound(a.pmul(Q[j],c.f)+target);fulls.append(full)
 assert sum(len(V.to_dict())for V in fulls)<=100000;U=[a.bound(fmpq_mpoly(t,a.C))for t in module['actual_known_column_unit_scales']]
 for V in U:a.unit(V)
 assert str((s-1)**2+s*l)not in list(map(str,a.units))
 return finish(a,st,{'actual_literal_QQ_parameter_weight_polynomials':list(map(str,W)),'actual_all10_full_f_correction_quotients':list(map(str,Q)),'actual_positive_parameter_AS_unit_target':str(T),'actual_positive_parameter_unit_factorization':'(n-1)*s^3*(s-1)^3*(s+1)*l^2*(n+l-3)^2','actual_target_phase_column':phase,'actual_target_phase_monomial':[0,1,2],'actual_target_original_column_known_parameter_unit':str(U[phase]),'all10_full_original_parameter_and_phase_coefficients_native_exact':True,'actual_sum_parameter_term_counts_over_all_phase_coefficients':sum(len(V.to_dict())for V in fulls),'all_closed_entire_original_r_one_qplus_AS_empty':True,'r_minus_one_is_AS_unit_on_entire_original_qplus_AS_domain':True,'H_NOT_assumed_unit':True,'logical_bridge':'Forall10phasecoefficients fullQQ ΣWi Cprime_ij=f*Qj+delta_j,hb²*T. Restoringknownunitcolumnscales andoriginalpositiveunitrowmaps givespositiveoriginalnecessarysum=T*U_hb²*h*b². Fresh232proveshASunitthroughoutENTIREr1, bglobalphysicalASunit230, parameterT/UknownASunitswithoutH. Thusallclosedr1qplusASempty, notmerelygeneric. By230globalphysicalr=uAonallqplusASparents,r=1cannotoccur, hence r-1 ASunitonentireqpluscurrentdomain. Allactualκconjugates/u/nil/negativeNakformalconjugation inherited. LiteralQQidentityonly; no moduli/LLL/coefficient-fieldhypothesis in conclusion.'})
