"""Exclude the inverse-phase n-leading-zero branch on original qplus h=0.

Reciprocal ell has a denominator in proved scalar parameter units. An actual
k-dependent A unit is removed from the Y column only by checked positive
quotients with base-unit denominators, without declaring Norm(A) a unit.
"""
import hashlib,json,signal,time
from flint import fmpq,fmpq_mpoly
from first_I_reflected_regular_points import archive
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient,finish
from first_I_diagonal_qplus_h_zero_A_pm_one_exclusion import matched_original_source
from verify_first_I_diagonal_qplus_h_zero_reference_Z_constant_unit import CERT as BASE239
INPUT='research_inputs/first_I_diagonal_qplus_h_zero_inverse_n_leading_zero_literal_A_column_quotients_nine_QQ_unit_weights.json.gz'


def matched_h_zero_source(previous240):
 assert previous240['s_minus_r_squared_is_AS_unit_on_entire_original_qplus_h_zero_AS_domain'];p=archive(BASE239);assert hashlib.sha256(json.dumps(p,sort_keys=True,separators=(',',':')).encode()).hexdigest()==previous240['fresh239_whole_reference_constant_E_unit_and_explicit_Z_inverse_sha256'];return matched_original_source(p)


def inverse_phase_n_leading_zero_original_source(previous240):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();H=a.bound((s-r)*(s-r*r)+s*r*l);J=a.bound(r*n*n+((r+1)*l-r*r-4*r-1)*n+l*l-3*(r+1)*l+3*(r*r+r+1));E=a.bound(r*(s-r)*n+r*(s-1)*l-(s-r)*(r*r+r+1));a.units=[n,n-1,n+1,n-3,s,s-1,s+1,r,r-1,l,H,J,s-r,E];old=matched_h_zero_source(previous240);O=[[a.decode(F)for F in row]for row in old['fresh_true_general_phase_h_zero_all15_binary_source']['actual_h_zero_necessary_frame']];half=a.poly(a.C.constant(fmpq(1,2)));quarter=a.poly(a.C.constant(fmpq(1,4)));ref=O[0];Q=[c.add(c.sub(ref[0],c.mul(half,ref[2])),c.mul(quarter,ref[4])),c.mul(half,c.sub(ref[2],ref[4])),c.mul(quarter,ref[4])];assert all(F[1]==a.o and F[0].degrees()[0]<=1 for F in Q);an=a.poly(coefficient(a,Q[0][0],0,1));bn=a.poly(coefficient(a,Q[1][0],0,1));assert not coefficient(a,Q[2][0],0,1);assert c.unit(an[0]);a.unit(an[1]);wg=c.mul(a.neg(bn),c.inv(an));assert not any(m[0]or m[3]for P in wg for m in P.to_dict());a.unit(wg[1]);assert not c.add(c.mul(an,wg),bn)[0];Xg=c.mul(c.sub(a.O,wg),half);R=[];scales=[]
 for row in O:
  constant=c.add(c.add(c.mul(c.mul(wg,wg),row[0]),c.mul(c.mul(Xg,wg),row[2])),c.mul(c.mul(Xg,Xg),row[4]));leading=c.add(c.mul(wg,row[1]),c.mul(Xg,row[3]));rr,ww=c.normalize([constant,leading],[a.O]);assert all(F[1]==a.o for F in rr);assert sum(len(F[0].to_dict())for F in rr)<=100000
  for F,G in zip([constant,leading],rr):assert not c.sub(c.mul(F,ww[0]),G)[0]
  R.append(rr);scales.append(ww[0])
 assert not R[0][1][0]and not R[0][0][0].degrees()[0]and R[0][0][0].degrees()[3]==1
 for F in R[0]:assert not any(m[0]for P in F for m in P.to_dict())
 ncoeff=[a.Z,bn,an];constant=[a.poly(coefficient(a,Q[2][0],0,0)),a.poly(coefficient(a,Q[1][0],0,0)),a.poly(coefficient(a,Q[0][0],0,0))]
 for original,cc,lc in zip([Q[2],Q[1],Q[0]],constant,ncoeff):assert not c.sub(c.add(cc,c.mul(a.poly(n),lc)),original)[0];assert cc[0].degrees()[3]<=1
 return finish(a,st,{'actual_known_original_h_zero_AS_parameter_units':list(map(str,a.units)),'actual_global_original_reference_Z_quadratic_b2_Zb_Z2':list(map(a.encode,Q)),'actual_reference_n_leading_w2_coefficient_known_unit_an':a.encode(an),'actual_reference_n_leading_w_coefficient_bn':a.encode(bn),'actual_closed_n_leading_inverse_phase_w_graph':a.encode(wg),'actual_closed_X_over_Z_graph':a.encode(Xg),'actual_all15_original_inverse_phase_closed_n_leading_two_component_source':[[a.encode(F)for F in row]for row in R],'actual_all15_known_unit_inverse_phase_row_scales':list(map(a.encode,scales)),'all30_original_inverse_phase_row_coefficient_backmaps_native_exact':True,'actual_global_reference_n_leading_coefficients_w0_w1_w2':list(map(a.encode,ncoeff)),'actual_global_reference_n_constant_coefficients_w0_w1_w2':list(map(a.encode,constant)),'all3_actual_global_n_linear_reference_coefficient_backmaps_native_exact':True,'logical_bridge':'Z=2X+bASunit238andbASunit230=>actualw=b/Zunit, X/Z=(1-w)/2,Y/Zactualremainingphase. OriginalreferenceQ/Z²isn*w*(an*w+bn)+C(w,l),anprovedunitusingnumericκnorm7andknownr/s-r. Closedan*w+bn=0thereforehasw=-bn/anwithonlyknownparameterdenominators,notNormofphaseleading. All15originalquadricsandall30unitrowmapsnative. Actualn-linearreferencecoefficientsretainedglobally,notapure-parameternlinearrelation.'})


def reciprocal_ell_graph_original_source(source):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();a.units=[n,n-1,n+1,n-3,s,s-1,s+1,r,r-1,s-r,s-r*r];R=[[a.decode(F)for F in row]for row in source['actual_all15_original_inverse_phase_closed_n_leading_two_component_source']];ref=R[0][0];assert ref[1]==a.o;A=coefficient(a,ref[0],3,1);B=coefficient(a,ref[0],3,0);assert ref[0]==a.bound(a.pmul(A,l)+B);assert B==a.bound(-(s-r*r)*(s-r)**3/4);a.unit(B);vg=a.norm(-A,B);a.unit(vg[1]);assert not c.add(a.poly(A),c.mul(a.poly(B),vg))[0]
 def hompoly(P,d):
  out=a.Z
  for j in range(max(0,int(P.degrees()[3]))+1):
   V=a.poly(coefficient(a,P,3,j))
   for _ in range(d-j):V=c.mul(V,vg)
   out=c.add(out,V)
  return out
 rows=[];scales=[];graphs=[]
 for row in R:
  assert all(F[1]==a.o for F in row);d=max([0]+[int(F[0].degrees()[3])for F in row]);rr=[];record=[]
  for P,D in row:
   F=hompoly(P,d);a.unit(F[1]);raw=a.z
   for j in range(max(0,int(P.degrees()[3]))+1):raw=a.bound(raw+a.pmul(a.pmul(coefficient(a,P,3,j),(-A)**(d-j)),B**j))
   full=a.bound(a.pmul((-A)**d,P)-raw);quotient,rem=divmod(full,ref[0]);assert not rem;assert a.bound(a.pmul(quotient,ref[0])+raw)==a.pmul((-A)**d,P);difference=a.bound(a.pmul(F[1],raw)-a.pmul(B**d,F[0]));qf,rf=divmod(difference,c.f);assert not rf;assert a.pmul(qf,c.f)==difference;record.append({'actual_reciprocal_ell_homogenization_power':d,'actual_positive_original_ell_linear_graph_quotient':str(quotient),'actual_full_k_correction_between_raw_homogeneous_and_closed_fraction':str(qf)});rr.append(F)
  assert sum(len(F[0].to_dict())for F in rr)<=100000;new,ww=c.normalize(rr,[a.O]);assert all(F[1]==a.o for F in new)
  for F,G in zip(rr,new):assert not c.sub(c.mul(F,ww[0]),G)[0]
  rows.append(new);scales.append(ww[0]);graphs.append(record)
 assert all(not F[0]for F in rows[0]);wg=a.decode(source['actual_closed_n_leading_inverse_phase_w_graph']);H=a.bound((s-r)*(s-r*r)+s*r*l);hv=hompoly(H,1);primitives=[];pweights=[]
 for F in [vg,wg,hv]:
  a.unit(F[1]);rr,ww=c.normalize([a.poly(F[0])],[a.O]);assert rr[0][1]==a.o;primitives.append(rr[0][0]);pweights.append(a.encode(ww[0]))
 Aprim,Wprim,Hprim=primitives;assert not c.sub(a.poly(Hprim),a.poly(c.red(a.pmul(-(k+2),Wprim))))[0];assert c.red(a.pmul(k,k+2))==a.o
 cols=[];polys=[[F[0]for F in row]for row in rows]
 for j in range(2):
  G=a.z
  for row in polys:
   for e in range(2):G=G.gcd(coefficient(a,row[j],4,e))
  U=a.o
  for F in a.units:
   while G and not G.is_constant()and not G%F:G=a.bound(G//F);U=a.pmul(U,F)
  a.unit(U);cols.append(U)
  for row in polys:row[j]=a.bound(row[j]//U)
 for i,row in enumerate(polys):
  for j,P in enumerate(row):assert a.pmul(P,cols[j])==rows[i][j][0]
 return finish(a,st,{'actual_known_base_AS_parameter_units':list(map(str,a.units)),'actual_original_ell_linear_AS_unit_constant_B':str(B),'actual_original_ell_linear_coefficient_A':str(A),'actual_inverse_ell_graph_v':a.encode(vg),'actual_all30_positive_original_reciprocal_ell_graphs':graphs,'actual_all15_inverse_ell_homogenized_two_component_source':[[str(P)for P in row]for row in polys],'actual_all15_inverse_ell_row_base_unit_scales':list(map(a.encode,scales)),'actual_two_first_column_base_unit_scales':list(map(str,cols)),'all30_reciprocal_ell_and_first_column_backmaps_native_exact':True,'actual_primitive_A_column_AS_unit':str(Aprim),'actual_primitive_W_H_AS_units':list(map(str,[Wprim,Hprim])),'actual_primitive_A_W_H_known_unit_normalizations':pweights,'actual_w_graph_fraction':a.encode(wg),'actual_H_times_inverse_ell_graph_fraction':a.encode(hv),'actual_H_primitive_equals_minus_k_plus_two_times_W_primitive_native_exact':True,'logical_bridge':'New240s-r²unitmakesB=-(s-r²)(s-r)³/4provedunit. RefA*l+B=0andoriginallASunitimplyAASunit; reciprocalactualv=1/l=-A/Bhasonlybaseunitdenominator, NEVERNormAinverse. Forall30originalpolynomialsrawhomogeneousgraphidentityisFULLQQactualk<=4beforef: (-A)^dP-raw=quotient*(A*l+B). Closedvhomogeneousfractionalsofullfbackchecked. Actualv,w,vHunitsmakeprimitiveA/W/Hunitsafterknownbasecontentsremoved. Allfirstcolumnbookkeepingrestored; Hprim=-(k+2)Wprimnative, notanunknownNormunitclaim.'})


def known_A_column_positive_quotients(source,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;a.units=[fmpq_mpoly(t,a.C)for t in source['actual_known_base_AS_parameter_units']];A=a.bound(fmpq_mpoly(source['actual_primitive_A_column_AS_unit'],a.C));assert str(A)==fixed['expected_actual_A_column_AS_unit'];assert source['actual_primitive_W_H_AS_units']==fixed['expected_actual_primitive_W_H_AS_units'];assert source['actual_two_first_column_base_unit_scales']==fixed['expected_first_known_base_column_scales'];literal=fixed['literal_all15_Y_column_A_positive_quotient_fractions'];assert len(literal)==15;R=[[a.bound(fmpq_mpoly(t,a.C))for t in row]for row in source['actual_all15_inverse_ell_homogenized_two_component_source']];rows=[];rowunits=[];quotients=[]
 for i,row in enumerate(R):
  S=row[1];V=a.decode(literal[i]);a.unit(V[1]);full=a.bound(a.pmul(A,V[0])-a.pmul(S,V[1]));Q,rem=divmod(full,c.f);assert not rem;assert a.pmul(Q,c.f)==full;assert not c.sub(c.mul(a.poly(A),V),a.poly(S))[0];rr,ww=c.normalize([a.poly(row[0]),V],[a.O]);assert all(F[1]==a.o for F in rr);assert sum(len(F[0].to_dict())for F in rr)<=100000
  for F,G in zip([a.poly(row[0]),V],rr):assert not c.sub(c.mul(F,ww[0]),G)[0]
  rows.append([F[0]for F in rr]);rowunits.append(ww[0]);quotients.append({'actual_Y_column_positive_quotient_fraction':a.encode(V),'actual_full_actual_k2_positive_division_minpoly_correction':str(Q)})
 selected=fixed['actual_selected_original_fifteen_indices'];assert selected==[1,2,3,4,5,7,8,9,10];texts=[[str(P)for P in rows[i]]for i in selected];assert texts==fixed['expected_nine_two_component_source_after_known_A_column_unit']
 return finish(a,st,{'actual_A_column_AS_unit':str(A),'actual_A_field_norm_NOT_COMPUTED_OR_USED_IN_FIXED_PROOF':True,'actual_all15_positive_Y_column_A_quotients':quotients,'actual_all15_after_A_column_unit_two_component_polynomial_source':[[str(P)for P in row]for row in rows],'actual_all15_row_base_unit_scales_after_A_column':list(map(a.encode,rowunits)),'actual_selected_original_fifteen_indices':selected,'actual_nine_two_component_source_after_known_A_column_unit':texts,'all30_A_column_and_row_positive_coefficient_backmaps_native_exact':True,'logical_bridge':'PrimitiveAisACTUALASunitfromlunitandRefA*l+B,notfromNormA. LoadliteralpositivequotientswithONLYprovedbaseunitdenominators. FixedproofdoesNOTcomputeNormAorperformanyformalNormAdivision. FullQQκ²identityA*Vnum-S*Vden=fQcheckedforeach15Ycolumn. Thusonlypositivebackmapswithknownbasepoles, NOinverse/ASunitassumptionforNormA. ActualunitphasechangeYnew=A*Yandrecordedfirstbasecolumnscale; firsttargetcolumnunchanged. Nineactualrowsretainedliterally.'})


def nine_positive_unit_and_global_n_leading(source,ell,columns,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();a.units=[fmpq_mpoly(t,a.C)for t in ell['actual_known_base_AS_parameter_units']];Wprim,Hprim=[a.bound(fmpq_mpoly(t,a.C))for t in ell['actual_primitive_W_H_AS_units']];base=a.bound(s*(s-1)**2*r**3*(r-1)**3*(s-r)**3*(s-r*r)**3);a.unit(base);T=a.pmul(a.pmul(base,Wprim),Hprim);assert str(T)==fixed['expected_raw_positive_AS_unit_target_before_k_reduction'];P=[[a.bound(fmpq_mpoly(t,a.C))for t in row]for row in columns['actual_nine_two_component_source_after_known_A_column_unit']];W=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['literal_nine_positive_QQ_parameter_weights']];Q=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['literal_two_full_actual_k_minpoly_corrections']];assert len(W)==9 and len(Q)==2
 for F in W:assert all(m[0]<=2 and m[1]<=4 and m[2]<=32 and not m[3]and m[4]<=1 for m in F.to_dict())
 assert sum(len(F.to_dict())for F in W)<=100000
 for j in range(2):
  full=a.z
  for i in range(9):full=a.bound(full+a.pmul(W[i],P[i][j]))
  target=T if j==0 else a.z;assert a.bound(a.pmul(Q[j],c.f)+target)==full
 return finish(a,st,{'actual_nine_literal_positive_QQ_parameter_weights':list(map(str,W)),'actual_two_full_actual_k_minpoly_corrections':list(map(str,Q)),'actual_raw_positive_AS_unit_target_before_k_reduction':str(T),'actual_raw_target_unit_factorization':'s(s-1)²r³(r-1)³(s-r)³(s-r²)³*Wprimitive*Hprimitive; eachACTUALunitonthisbranch, NOunknownNormunitassumption.','all2_full_QQ_actual_k_quadratic_positive_unit_coefficient_identities_native_exact':True,'all_closed_original_h_zero_inverse_phase_n_leading_zero_AS_empty':True,'actual_phase_L_equals_an_b_plus_bn_Z_is_AS_unit_on_entire_qplus_h_zero':True,'actual_n_is_unique_for_fixed_s_r_ell_w_k_on_entire_h_zero_AS':True,'actual_n_independent_reference_constant_phase_C_is_AS_unit_on_h_zero':True,'actual_global_n_leading_coefficients_w0_w1_w2':source['actual_global_reference_n_leading_coefficients_w0_w1_w2'],'actual_global_n_constant_coefficients_w0_w1_w2':source['actual_global_reference_n_constant_coefficients_w0_w1_w2'],'logical_bridge':'LiteralnineQQκ1weights/sourceκ1fullexpandedgiveall2identitiesΣWiPij=delta_j0*T+fQj, actualTkeptκ². TunitONLYbecauseitsknownbasefactorsandactualW/Hphase-derivedunits, neverNormW. Restoreallknownbase/Acolumnandrowmaps: original15necessitiesforcepositiveASunit*T*Z²=0, contradictionZunit238. Entireclosedan*w+bn=0ASempty. ThusactualL=an*b+bn*ZASunitonwholeh0ONLY; b,Zunit=>nleadingw*(an*w+bn)unit. Globalreferenceisn*w*(an*w+bn)+C(w,l)=0; nactualASunit=>CalsoASunitandn=-C/[w*(an*w+bn)]uniqueforfixedactuals,r,l,w,k. NOunknownNormofL/Cinversion,nopure-parentnlinear/freeness/ASsufficiency/allh0emptyclaim.'})
