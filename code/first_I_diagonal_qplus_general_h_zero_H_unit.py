"""All-closed qplus: h=0 and H=0 is AS empty; H is an AS unit on h=0.

Every original source is freshly reobtained through the fixed 233 chain.
Actual k remains in QQ[k]/(k^2+2*k-1), with full native products.
"""
import hashlib,json,signal,time
from flint import fmpq_mpoly
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,finish
from first_I_reflected_regular_points import archive
BASE232='certificates/first_I_diagonal_qplus_closed_r_one_h_zero_AS_empty_nine_positive_scalar_weights_global_h_AS_unit_two_affine_phase_cubic_chart.json.gz'
BASE231='certificates/first_I_diagonal_qplus_closed_r_one_h_zero_H_AS_unit_global_positive_phase_graph_and_monic_quadratic_finite_six_fibres.json.gz'
INPUT='research_inputs/first_I_diagonal_general_qplus_h_zero_closed_H_thirteen_positive_QQ_linear_weights_known_parameter_unit.json.gz'

def general_units(c):
 a=c.a;n,s,r,l,k=a.C.gens();J=r*n*n+((r+1)*l-r*r-4*r-1)*n+l*l-3*(r+1)*l+3*(r*r+r+1)
 a.units=[n,n-1,n+1,n-3,s,s-1,s+1,r,r-1,l,J]
 return J

def fresh_general_original_source(previous):
 st=time.monotonic();signal.alarm(120);p232=archive(BASE232);assert hashlib.sha256(json.dumps(p232,sort_keys=True,separators=(',',':')).encode()).hexdigest()==previous['fresh232_whole_original_h_zero_AS_empty_global_h_unit_and_all15_cubic_source_sha256'];p231=archive(BASE231);assert hashlib.sha256(json.dumps(p231,sort_keys=True,separators=(',',':')).encode()).hexdigest()==p232['fresh231_whole_original_source_H_unit_global_phase_graph_monic_cubic_quadratic_tower_sha256'];assert previous['entire_original_qplus_AS_require_r_minus_one_nonzero'];src=p231['fresh_physical_r_l_s_closed_qplus_all15_original_Q'];c=Closed();a=c.a;J=general_units(c);old=arithmetic(('n','u','r','l','k'));mons=sorted({tuple(m)for rec in src['records']for m,t in rec['actual_physical_r_l_Q']});assert len(mons)==9;O=[]
 for rec in src['records']:
  dd={}
  for mo,text in rec['actual_physical_r_l_Q']:
   P=fmpq_mpoly(text,old.C);assert all(not int(m[1])%2 for m in P.to_dict());Q=a.bound(a.C.from_dict({(int(m[0]),int(m[1])//2,int(m[2]),int(m[3]),int(m[4])):v for m,v in P.to_dict().items()}));back=old.bound(old.C.from_dict({(int(m[0]),2*int(m[1]),int(m[2]),int(m[3]),int(m[4])):v for m,v in Q.to_dict().items()}));assert back==P;dd[tuple(mo)]=a.poly(Q)
  O.append([dd.get(m,a.Z)for m in mons])
 R=[row[:]for row in O];W=[[a.O if i==j else a.Z for j in range(15)]for i in range(15)];owners=list(range(15));R[0],R[10]=R[10],R[0];W[0],W[10]=W[10],W[0];owners[0],owners[10]=owners[10],owners[0];at=mons.index((1,0,1,0));pivot=R[0][at];assert c.unit(pivot[0]);a.unit(pivot[1]);iv=c.inv(pivot);R[0]=[c.mul(F,iv)for F in R[0]];W[0]=[c.mul(F,iv)for F in W[0]]
 for i in range(1,15):
  value=R[i][at]
  if not value[0]:continue
  R[i]=[c.sub(F,c.mul(value,G))for F,G in zip(R[i],R[0])];W[i]=[c.sub(F,c.mul(value,G))for F,G in zip(W[i],W[0])];R[i],W[i]=c.normalize(R[i],W[i])
 for i in range(15):
  for j in range(9):
   V=a.Z
   for h in range(15):
    if W[i][h][0]and O[h][j][0]:V=c.add(V,c.mul(W[i][h],O[h][j]))
   assert not c.sub(V,R[i][j])[0]
 assert R[0][at]==a.O and all(not row[at][0]for row in R[1:])
 return finish(a,st,{'actual_phase2_monomials':list(map(list,mons)),'actual_original_physical_closed_Q':[[a.encode(F)for F in row]for row in O],'actual_necessary_field_frame':[[a.encode(F)for F in row]for row in R],'actual_positive_all15_original_Q_weights':[[a.encode(F)for F in row]for row in W],'actual_owner_order':owners,'actual_known_parameter_AS_units':list(map(str,a.units)),'all135_full_original_positive_coefficient_identities':True,'all_u_even_descent_backward_maps_exact':True,'actual_general_J':str(J),'fresh_fixed_chain_233_232_231_matched_before_archive_source_reuse':True})

def general_h_zero_original_phase_source(source):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();J=r*n*n+((r+1)*l-r*r-4*r-1)*n+l*l-3*(r+1)*l+3*(r*r+r+1);a.units=[n,n-1,n+1,n-3,s,s-1,s+1,r,r-1,l,J];d=source;R=[[a.decode(F)for F in row]for row in d['actual_necessary_field_frame']];mons=list(map(tuple,d['actual_phase2_monomials']));lk={m:j for j,m in enumerate(mons)};anchor=R[0];assert anchor[lk[(1,0,1,0)]]==a.O;alpha=anchor[lk[(0,1,1,0)]];delta=anchor[lk[(0,0,1,1)]];None
 # Actual h=x0+alpha*x1+delta*b, determinant one in phase coordinates.
 forms=[{(1,0,0):a.neg(alpha),(0,0,1):a.neg(delta)},{(1,0,0):a.O},{(0,1,0):a.O},{(0,0,1):a.O}]
 def pmul(P,Q):
  D={}
  for m,F in P.items():
   for mm,G in Q.items():
    loc=tuple(x+y for x,y in zip(m,mm));D[loc]=c.add(D.get(loc,a.Z),c.mul(F,G))
  return{m:F for m,F in D.items()if F[0]}
 newmons=[(0,0,2),(0,1,1),(1,0,1),(1,1,0),(2,0,0)];O=[]
 for row in R:
  out={}
  for mo,F in zip(mons,row):
   if not F[0]:continue
   poly={(0,0,0):F}
   for j,e in enumerate(mo):
    for _ in range(e):poly=pmul(poly,forms[j])
   for m,G in poly.items():out[m]=c.add(out.get(m,a.Z),G)
  out={m:F for m,F in out.items()if F[0]};assert set(out)<=set(newmons);O.append([out.get(m,a.Z)for m in newmons])
 OO=[];units=[]
 for row in O:
  rr,ww=c.normalize(row,[a.O]);OO.append(rr);units.append(a.encode(ww[0]))
 N=[[F[0]for F in row]for row in OO];colunits=[]
 for j in range(5):
  G=a.z
  for row in N:
   for e in range(2):G=G.gcd(coefficient(a,row[j],4,e))
  U=a.o
  for factor in a.units:
   while G and not G.is_constant()and not G%factor:G=G//factor;U=a.pmul(U,factor)
  a.unit(U);colunits.append(str(U))
  for i,row in enumerate(N):row[j]=a.bound(row[j]//U);assert a.pmul(row[j],U)==OO[i][j][0]
 
 H=a.bound((s-r)*(s-r*r)+s*r*l);assert OO[0][4]==a.poly(a.bound(-(s-1)*H));assert not OO[0][1][0]and not OO[0][3][0]
 return finish(a,st,{'actual_h_linear_form':'h=x0+alpha*x1+delta*b, determinant1','actual_alpha':a.encode(alpha),'actual_delta':a.encode(delta),'actual_H':str(H),'actual_binary_phase_monomials_x1_Y_b':list(map(list,newmons)),'actual_h_zero_necessary_frame':[[a.encode(F)for F in row]for row in OO],'actual_h_zero_row_known_unit_multipliers':units,'actual_anchor_X_square_coefficient':a.encode(OO[0][4]),'actual_anchor_X_square_coefficient_equals_minus_s_minus_one_times_H':True,'h_zero_phase_map_has_determinant_one_no_unknown_parameter_poles':True})

def closed_H_original_phase_unit_frame(source):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();f=c.f;J=r*n*n+((r+1)*l-r*r-4*r-1)*n+l*l-3*(r+1)*l+3*(r*r+r+1);H=s*s-s*r*r+s*r*l-s*r+r**3;LN=-s*s+s*r*r+s*r-r**3;LD=s*r;a.units=[n,n-1,n+1,n-3,s,s-1,s+1,r,r-1,s-r,s-r*r];d=source
 def graph(P):
  out=a.Z
  for j in range(max(0,int(P.degrees()[3]))+1):
   co=coefficient(a,P,3,j)
   if co:out=c.add(out,a.norm(a.pmul(co,LN**j),LD**j))
  return out
 assert not graph(H)[0];JL=graph(J);a.unit(JL[1]);_,facts=JL[0].factor();jfact=[]
 for G,e in facts:
  if not G.is_constant()and G not in a.units:a.units.append(G);jfact.append([str(G),int(e)])
 a.unit(JL[0]);LL=graph(l);a.unit(LL[0]);a.unit(LL[1]);O=[]
 for row in d['actual_h_zero_necessary_frame']:
  rr=[]
  for F in row:
   F=a.decode(F);N,D=graph(F[0]),graph(F[1]);a.unit(D[0]);a.unit(D[1]);G=c.mul(N,c.inv(D));a.unit(G[1]);rr.append(G)
  O.append(rr)
 
 N1=a.bound(n*s*r-s*s-s*r-r*r);N2=a.bound(n*s*r*r-s*s-s*r*r-r**4);assert JL==a.norm(a.pmul(N1,N2),a.bound(s*s*r*r));assert LL==a.norm(a.bound(-(s-r)*(s-r*r)),s*r)
 R,W,rank,piv,owners=c.gauss(O);assert rank==2 and piv==[3,4] and owners==[1,3,2,0,4,5,6,7,8,9,10,11,12,13,14]
 for i in range(15):
  for j in range(5):
   V=a.Z
   for h in range(15):
    if W[i][h][0]and O[h][j][0]:V=c.add(V,c.mul(W[i][h],O[h][j]))
   assert not c.sub(V,R[i][j])[0]
 return finish(a,st,{'actual_H':str(H),'actual_H_zero_ell_numerator':str(LN),'actual_H_zero_ell_denominator':str(LD),'actual_closed_J':a.encode(JL),'actual_closed_J_factors':jfact,'actual_known_parameter_AS_unit_texts':list(map(str,a.units)),'actual_necessary_closed_H_input_frame':[[a.encode(F)for F in row]for row in O],'actual_necessary_closed_H_frame':[[a.encode(F)for F in row]for row in R],'actual_positive_closed_H_all15_weights':[[a.encode(F)for F in row]for row in W],'rank':rank,'pivots':piv,'owners':owners,'all75_full_original_positive_closed_H_coefficient_identities':True,'actual_closed_ell_and_J_graphs_and_known_unit_factorizations_exact':True})

def positive_closed_H_linear_coefficient_module(source):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;d=source;a.units=[fmpq_mpoly(t,a.C)for t in d['actual_known_parameter_AS_unit_texts']];n,s,r,l,k=a.C.gens();R=[[a.decode(F)for F in row]for row in d['actual_necessary_closed_H_frame']];assert d['pivots']==[3,4];O=[row[:3]for row in R[2:]];assert all(not F[0]for row in R[2:]for F in row[3:]);N=[];rowunits=[]
 for row in O:
  rr,ww=c.normalize(row,[a.O]);N.append([F[0]for F in rr]);rowunits.append(a.encode(ww[0]))
 colunits=[]
 for j in range(3):
  G=a.z
  for row in N:
   for e in range(2):G=G.gcd(coefficient(a,row[j],4,e))
  U=a.o
  for F in a.units:
   while G and not G.is_constant()and not G%F:G=G//F;U=a.pmul(U,F)
  a.unit(U);colunits.append(U)
  for row in N:row[j]=a.bound(row[j]//U)
 
 for i,row in enumerate(N):
  for j,P in enumerate(row):assert not c.sub(a.poly(a.pmul(P,colunits[j])),c.mul(a.decode(rowunits[i]),O[i][j]))[0]
 return finish(a,st,{'actual_all13_positive_linear_necessary_rows':[[str(P)for P in row]for row in N],'actual_known_unit_column_scales':list(map(str,colunits)),'actual_known_unit_row_scales':rowunits,'actual_known_parameter_AS_units':list(map(str,a.units)),'all39_positive_original_coefficient_column_backmaps_exact':True,'all13_remaining_quadrics_divisible_by_known_physical_phase_unit_b':True,'logical_bridge':'Rows2..14havenoXYorX²aftertwoexactunitpivots,soeveryremainingoriginalnecessaryquadric is b*(A*b+B*Y+C*X). By230physicalbASunit theyimplythe13actualpositiveLINEARnecessities. Rowknownunits/columnknownunitsretained; rescalingiscoefficientbookkeepingonly.'})

def positive_closed_H_AS_exclusion(source,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();a.units=[fmpq_mpoly(t,a.C)for t in source['actual_known_parameter_AS_units']];assert source['actual_all13_positive_linear_necessary_rows']==fixed['expected_thirteen_linear_coefficient_rows'];assert source['actual_known_unit_column_scales']==fixed['expected_known_unit_column_scales'];P=[[a.bound(fmpq_mpoly(t,a.C))for t in row]for row in source['actual_all13_positive_linear_necessary_rows']];W=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['literal_thirteen_QQ_positive_parameter_weights']];Q=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['literal_three_full_actual_k_minpoly_corrections']];assert len(W)==13 and len(Q)==3;assert all(V.degrees()[4]<=1 for V in W);N1=a.bound(n*s*r-s*s-s*r-r*r);N2=a.bound(n*s*r*r-s*s-s*r*r-r**4);T=a.pmul(a.bound(r*r*(r-1)*(s-r)*(s-1)**2),a.pmul(a.pmul(N1,N1),a.pmul(N2,N2)));assert str(T)==fixed['expected_positive_known_parameter_AS_unit_target'];a.unit(T);values=[]
 for j in range(3):
  ans=a.z
  for wi,row in zip(W,P):
   if wi and row[j]:ans=a.bound(ans+a.pmul(wi,row[j]))
  target=T if j==0 else a.z;assert ans==a.bound(a.pmul(Q[j],c.f)+target);values.append(ans)
 assert sum(len(V.to_dict())for V in values)<=100000
 for t in source['actual_known_unit_column_scales']:a.unit(fmpq_mpoly(t,a.C))
 return finish(a,st,{'actual_thirteen_literal_QQ_positive_parameter_weights':list(map(str,W)),'actual_three_full_actual_k_minpoly_corrections':list(map(str,Q)),'actual_positive_known_parameter_AS_unit_target':str(T),'actual_known_parameter_unit_factorization':'r²*(r-1)*(s-r)*(s-1)²*N1²*N2²','all3_full_original_parameter_and_phase_coefficients_native_exact':True,'actual_sum_parameter_terms_across_phase_coefficients':sum(len(V.to_dict())for V in values),'all_closed_original_qplus_h_zero_and_H_zero_AS_empty':True,'H_is_AS_unit_on_entire_original_qplus_h_zero_AS_domain':True,'H_NOT_declared_AS_unit_outside_h_zero':True,'logical_bridge':'FullQQΣWiCprime_ij=fQj+delta_j,b*T forALL3actualphasecoefficients. Restoringtheknownunitcolumnmaps yields T*U_b*b aspositiveactuallinearnecessity. ThesecomeonlyfromoriginalnecessaryquadricsbyknownparameterunitsanddivisionbyprovedphysicalbASunit. Onh=H=0 parameterTandU_bareknownASunitsfromell/J/r-1; physicalbASunit. ContradictionforALLclosedn,s,r,k andallkconjugates. ThereforeHcannotvanishonoriginalASh0, givingH_AS_unitONLYonthisclosedphasechart.'})

def entire_h_zero_monic_quadratic_chart(source,exclusion):
 st=time.monotonic();signal.alarm(120);assert exclusion['H_is_AS_unit_on_entire_original_qplus_h_zero_AS_domain'];c=Closed();a=c.a;n,s,r,l,k=a.C.gens();general_units(c);H=a.bound((s-r)*(s-r*r)+s*r*l);a.units.append(H);O=[[a.decode(F)for F in row]for row in source['actual_h_zero_necessary_frame']];A=O[0][4];assert A==a.poly(a.bound(-(s-1)*H));assert c.unit(A[0]);a.unit(A[1]);iv=c.inv(A);Q=[c.mul(F,iv)for F in O[0]];assert Q[4]==a.O and not Q[1][0]and not Q[3][0];rest=[];weights=[]
 for row in O:
  W=row[4];new=[c.sub(F,c.mul(W,G))for F,G in zip(row,Q)];assert not new[4][0]
  for F,N,G in zip(row,new,Q):assert not c.sub(F,c.add(N,c.mul(W,G)))[0]
  rest.append(new[:4]);weights.append(a.encode(W))
 return finish(a,st,{'actual_h_zero_H_AS_unit_used_only_after_closed_exclusion':str(H),'actual_monic_X_quadratic_b2_bY_Xb_XY_X2':list(map(a.encode,Q)),'actual_all15_Y_linear_necessity_rows_b2_bY_Xb_XY':[[a.encode(F)for F in row]for row in rest],'actual_positive_monic_X_square_reduction_weights':weights,'all75_original_forward_backward_coefficients_exact':True,'actual_normalized_phase_chart':'b=1, X=x1/b, Y=x2/b, x0/b=-alpha*X-delta onh0; monicX²+pX+q=0and14equations(a_i X+b_i)Y+c_i X+d_i=0.','all_closed_fixed_parent_parameters_at_most_two_X_values':True,'Y_NOT_claimed_unique_or_finite_without_further_proof':True,'h_NOT_declared_AS_unit_on_general_qplus':True})
