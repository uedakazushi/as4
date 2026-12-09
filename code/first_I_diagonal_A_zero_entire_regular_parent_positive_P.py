"""Entire regular A0D1 parent: all-closed LC gate and positive P-unit identity."""
import signal,time
from flint import fmpq_mpoly,fmpq,fmpq_mat
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,primitive,finish
INPUT='research_inputs/first_I_diagonal_A_zero_entire_regular_parent_scaled_x_cubic_closed_LC_F2_F12_positive_one_three_bivariate_P_unit_weights.json.gz'

def scaled_sources(previous,fixed):
 st=time.monotonic();signal.alarm(120);a=arithmetic(('x','s','k'));xx,s,k=a.C.gens();old=arithmetic(('p','s','k'));f=previous['fresh_all_original_parameter_scalar_Nec_P_frames_and_uniform_fibers'];S=fmpq_mpoly(previous['fresh_two_fixed_QQ_closed_S_zero_exclusion_and_Q2_h0_unit']['actual_new_S_AS_unit_text'],a.C);plain=a.bound;maxkw=[0];maxsw=[0]
 def bound(P):
  P=plain(P)
  for mo in P.to_dict():
   kw=4*int(mo[0])+int(mo[2]);sw=int(mo[0])+int(mo[1]);maxkw[0]=max(maxkw[0],kw);maxsw[0]=max(maxsw[0],sw);assert kw<=100 and sw<=100
  return P
 a.bound=bound

 def image(text):
  P=fmpq_mpoly(text,old.C)
  if not P:return a.z,{'zero':True}
  d=int(P.degrees()[0]);ans=a.z;terms=[]
  for j in range(d+1):
   V=a.bound(a.C.from_dict({(d-j,int(m[1]),int(m[2])):v for m,v in P.to_dict().items()if m[0]==j}))
   for h in range(j):V=a.pmul(V,S)
   ans=a.bound(ans+V);terms.append(str(V))
  back=old.z;So=fmpq_mpoly(str(S),old.C)
  # Full physical-x coefficient polynomials; kappa stays an actual variable.
  # This changes multiplication order, not the degree/time/memory gates.
  for ex in range(d+1):
   U=old.C.from_dict({(d-ex,int(mo[1]),int(mo[2])):v for mo,v in ans.to_dict().items()if int(mo[0])==ex})
   for h in range(ex):U=old.pmul(U,So)
   back=old.bound(back+U)
  power=old.o
  for h in range(d):power=old.pmul(power,So)
  assert back==old.pmul(power,P)
  return ans,{'old_p_degree':d,'actual_scaled_inverse_terms':terms,'full_back_identity':'p^d*image(S/p)=S^d*oldP','all_backward_coefficients_exact':True}
 a.units=[xx,S];unitrecords=[]
 for txt in f['actual_working_parameter_AS_unit_texts']:
  U,im=image(txt)
  if U.is_constant():continue
  sc,ff=U.factor();back=a.C.constant(sc)
  for Z,e in ff:
   for h in range(int(e)):back=a.pmul(back,Z)
   Z=Z/Z.leading_coefficient()
   if Z not in a.units:a.units.append(Z)
  assert back==U;unitrecords.append({'old_parameter_unit':txt,'actual_physical_x_unit_image':str(U),'full_forward_backward_map':im,'factors':[[str(Z),int(e)]for Z,e in ff]})
 rows={r['source_index']:r['actual_primitive_parameter_scalar']for r in f['actual_all18_parameter_scalar_frames_including_P_and_old_reference_H3']};Q,im=image(rows[17]);S3=a.pmul(a.pmul(S,S),S);QR,rem=divmod(Q,S3);assert not rem;assert a.pmul(QR,S3)==Q;QR=primitive(a,QR);qminus=k*k-2*k-1;lc=coefficient(a,QR,0,3);assert lc==qminus*qminus;a.unit(lc);H=a.norm(QR,lc);assert str(QR)==fixed['expected_scaled_reference_x3_text']

 def normal(F):
  before=F;U=a.o
  for unit in a.units:
   while F[0]and not F[0].is_constant()and not F[0]%unit:F=a.norm(F[0]//unit,F[1]);U=a.pmul(U,unit)
  assert a.mul(F,a.poly(U))==before;a.unit(U);a.unit(F[1]);assert all(not mo[0]for mo in F[1].to_dict());return F,U

 def reduce(F):
  steps=[]
  while F[0]and F[0].degrees()[0]>=3:
   d=int(F[0].degrees()[0]);before=F;wgt=a.mul(a.norm(coefficient(a,F[0],0,d),F[1]),a.poly(xx**(d-3)));F=a.sub(F,a.mul(wgt,H));assert a.add(F,a.mul(wgt,H))==before;F,U=normal(F);steps.append({'actual_monic_x3_weight':a.encode(wgt),'actual_known_AS_unit_content_removed':str(U),'actual_new_fraction':a.encode(F)})
  F,U=normal(F);return F,steps
 records=[]
 for idx in [16,2,12,3,6,7,8,9,10,13,14,15,0,17,1,4,5,11]:
  P,mapping=image(rows[idx]);F,steps=reduce(a.poly(P));N=primitive(a,F[0])if F[0]else F[0]
  assert str(N)==fixed['expected_initial_x2_necessity_and_P_rows'][str(idx)]
  records.append({'owner':idx,'role':'ACTUAL_P_AS_UNIT'if idx==16 else'NECESSARY','actual_old_scalar_text':rows[idx],'actual_physical_scaled_inverse_map':mapping,'actual_initial_scaled_x_image':str(P),'actual_initial_positive_x3_steps':steps,'actual_initial_fraction':a.encode(F),'actual_primitive_x2_text':str(N)})
 return finish(a,st,{'actual_reference_x3_polynomial':str(QR),'actual_monic_x3_fraction':a.encode(H),'actual_S_AS_unit':str(S),'working_physical_unit_texts':list(map(str,a.units)),'records':records,'all18_original_Nec_P_reference_frames_reconstructed':True,'native_original_kappa_weight_4dx_plus_dk':maxkw[0],'native_s_weight_dx_plus_ds':maxsw[0],'backward_native_products':old.products,'backward_native_maxdegrees':old.maxdegrees,'backward_native_maxbits':old.maxbits,'logical_bridge':'x=S/p genuinephysicalASunit. Fullx^dF(S/x)coefficientimagesandp^dimage(S/p)=S^dF backwardidentities. All18initialframeskeptincludingactualP16/extraNec0/essentialoldH3. Qx3LCqminus²unit. No unknownxnorminverse.'})

def bivariate_sources(x,closed,fixed):
 assert closed['all_closed_original_linear_LC_zero_AS_empty']
 st=time.monotonic();signal.alarm(120);a=arithmetic(('x','s','k'));xx,s,k=a.C.gens();L=fmpq_mpoly(next(r for r in x['records']if r['owner']==2)['actual_primitive_x2_text'],a.C);A=coefficient(a,L,0,1);B=coefficient(a,L,0,0);plain=a.bound;maxkw=[0]
 def bound(P):
  P=plain(P)
  for mo in P.to_dict():maxkw[0]=max(maxkw[0],4*int(mo[0])+int(mo[2]));assert 4*int(mo[0])+int(mo[2])<=100
  return P
 a.bound=bound

 def image(P):
  if not P:return a.z,{'zero':True}
  d=int(P.degrees()[0]);result=a.z;terms=[]
  for j in range(d+1):
   V=coefficient(a,P,0,j)
   for h in range(j):V=a.pmul(V,-B)
   for h in range(d-j):V=a.pmul(V,A)
   result=a.bound(result+V);terms.append(str(V))
  AD=a.o
  for h in range(d):AD=a.pmul(AD,A)
  diff=a.bound(a.pmul(AD,P)-result);q,rem=divmod(diff,L);assert not rem;assert a.bound(a.pmul(q,L)+result)==a.pmul(AD,P)
  return result,{'degree':d,'actual_full_homogeneous_terms':terms,'actual_original_x_weight':str(AD),'actual_Lx_correction':str(-q)}
 a.units=[];unitmaps=[]
 for role,text in [('new_LC_unit',str(A)),('new_Lx_constant_unit',str(B))]+[('old_physical_AS_unit',t)for t in x['working_physical_unit_texts']]:
  P=fmpq_mpoly(text,a.C);U,im=image(P);assert U;sc,ff=U.factor();back=a.C.constant(sc)
  for f,e in ff:
   for j in range(int(e)):back=a.pmul(back,f)
   f=f/f.leading_coefficient()
   if not f.is_constant()and f not in a.units:a.units.append(f)
  assert back==U;unitmaps.append({'role':role,'original_AS_unit':text,'actual_parameter_unit_image':str(U),'actual_positive_image':im,'factorization':[[str(f),int(e)]for f,e in ff]})
 records=[];sources=[];owners=[];target=None;constant_unit_owner=None
 allrows=[{'owner':r['owner'],'role':r['role'],'text':r['actual_primitive_x2_text']}for r in x['records']]+[{'owner':18,'role':'NECESSARY_REFERENCE_X3','text':x['actual_reference_x3_polynomial']}]
 for rec in allrows:
  owner=rec['owner'];P=fmpq_mpoly(rec['text'],a.C)
  if not P:continue
  raw,im=image(P);N=raw;U=a.o
  for unit in a.units:
   while N and not N.is_constant()and not N%unit:N=a.bound(N//unit);U=a.pmul(U,unit)
  assert a.pmul(N,U)==raw;a.unit(U);N=primitive(a,N)if N else N;records.append({'owner':owner,'role':rec['role'],'actual_original_x_polynomial':str(P),'actual_positive_homogeneous_image':im,'actual_raw_scalar':str(raw),'actual_known_AS_unit_removed':str(U),'actual_primitive_s_k_scalar':str(N)})
  if rec['role']=='ACTUAL_P_AS_UNIT':target=N
  elif N and N not in sources and -N not in sources:sources.append(N);owners.append(owner)
  if N and N.is_constant()and rec['role']!='ACTUAL_P_AS_UNIT':constant_unit_owner=owner
 assert {str(r['owner']):r['actual_primitive_s_k_scalar']for r in records}==fixed['expected_bivariate_scalar_rows']
 assert str(target)==fixed['expected_bivariate_P_unit']
 return finish(a,st,{'actual_Lx':str(L),'actual_A_AS_unit':str(A),'actual_B_AS_unit':str(B),'all_parameter_unit_image_bridges':unitmaps,'working_parameter_AS_unit_texts':list(map(str,a.units)),'records':records,'actual_P_scalar_unit':str(target),'native_original_kappa_weight_4dx_plus_dk':maxkw[0],'all_original_Nec_P_and_essential_x3_reference_kept':True,'logical_bridge':'ONLYafterallclosedLCzeroASexclusions,AunitandB=-Axunit. Alloldunits/full18NecPframesandESSENTIALreferenceQx3owner18fullhomogeneousx=-B/A maps, positiveLxcorrections. Knownunitcontentonly.'})

def closed_leading_gate(x,fixed):
 st=time.monotonic();signal.alarm(120);a=arithmetic(('x','s','k'));xx,s,k=a.C.gens();a.units=[]
 for text in x['working_physical_unit_texts']:
  U=fmpq_mpoly(text,a.C)
  if not any(m[0]for m in U.to_dict())and not U.is_constant():a.units.append(U)
 L=fmpq_mpoly(next(r for r in x['records']if r['owner']==2)['actual_primitive_x2_text'],a.C);assert str(L)==fixed['expected_low_x_linear_text']and L.degrees()[0]==1
 polys=[];trace=[]
 for j in [1,0]:
  raw=coefficient(a,L,0,j);N=raw;U=a.o
  for unit in a.units:
   while N and not N.is_constant()and not N%unit:N=a.bound(N//unit);U=a.pmul(U,unit)
  assert a.pmul(N,U)==raw;a.unit(U);P=primitive(a,N);scale=N.leading_coefficient()/P.leading_coefficient();assert a.bound(P*scale)==N;polys.append(P);trace.append({'original_coefficient':str(raw),'known_unit_removed':str(U),'primitive':str(P),'numeric_scale':str(scale)})
 E,B=polys;assert [str(E),str(B)]==fixed['expected_closed_LC_two_primitive_polynomials']
 W=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['actual_two_positive_QQ_resultant_weights']];R=a.bound(fmpq_mpoly(fixed['actual_s_Sylvester_resultant'],a.C));assert a.bound(a.pmul(W[0],E)+a.pmul(W[1],B))==R
 F2=a.bound(fmpq_mpoly(fixed['actual_F2_minpoly'],a.C));F12=a.bound(fmpq_mpoly(fixed['actual_F12_minpoly'],a.C));K=a.bound(fmpq_mpoly(fixed['actual_known_pure_kappa_resultant_unit_factor'],a.C));a.unit(K);assert a.pmul(K,a.pmul(a.pmul(F2,F2),a.pmul(F2,F12)))==R
 syl=finish(a,st,{'actual_Lx':str(L),'actual_coefficient_unit_normalizations':trace,'actual_closed_necessary_E6_B4':list(map(str,polys)),'actual_s_resultant':str(R),'actual_two_fixed_positive_QQ_resultant_weights':list(map(str,W)),'known_resultant_unit_factor':str(K),'all_closed_LC_zero_kappa_supported_on_F2_or_F12':True})
 records=[]
 for fieldname in ['F2','F12']:
  st=time.monotonic();signal.alarm(120);a=arithmetic(('x','s','k'));xx,s,k=a.C.gens();plain=a.bound
  def bound(P):
   P=plain(P)
   for mo in P.to_dict():assert 4*int(mo[0])+int(mo[2])<=100 and int(mo[0])+int(mo[1])<=100
   return P
  a.bound=bound;F=a.bound(fmpq_mpoly(fixed['actual_'+fieldname+'_minpoly'],a.C));d=int(F.degrees()[2]);fm=a.bound(F/F.leading_coefficient());E=fmpq_mpoly(str(E),a.C);B=fmpq_mpoly(str(B),a.C)
  def kred(P):
   while P and P.degrees()[2]>=d:
    j=int(P.degrees()[2]);W=a.pmul(coefficient(a,P,2,j),k**(j-d));old=P;P=a.bound(P-a.pmul(W,fm));assert a.bound(P+a.pmul(W,fm))==old
   return P
  inverse_records=[]
  def inv_field(U):
   U=kred(U);M=fmpq_mat(d,d)
   assert d*d<=2000000
   for j in range(d):
    P=kred(a.pmul(U,k**j));assert all(not mo[0]and not mo[1]for mo in P.to_dict())
    for i in range(d):M[i,j]=P.to_dict().get((0,0,i),fmpq(0))
   rhs=fmpq_mat(d,1);rhs[0,0]=1;sol=M.solve(rhs);V=a.bound(a.C.from_dict({(0,0,j):sol[j,0]for j in range(d)}));assert kred(a.pmul(U,V))==a.o;inverse_records.append({'original_field_element':str(U),'all_conjugate_inverse':str(V)});return V
  iE=inv_field(coefficient(a,E,1,2));Es=kred(a.pmul(iE,E));assert coefficient(a,Es,1,2)==a.o
  def sred(P,relation,degree):
   P=kred(P)
   while P and P.degrees()[1]>=degree:
    j=int(P.degrees()[1]);W=a.pmul(coefficient(a,P,1,j),s**(j-degree));old=P;P=a.bound(P-a.pmul(W,relation));assert a.bound(P+a.pmul(W,relation))==old;P=kred(P)
   return P
  Br=sred(B,Es,2);assert Br.degrees()[1]==1;iB=inv_field(coefficient(a,Br,1,1));Srel=kred(a.pmul(iB,Br));assert coefficient(a,Srel,1,1)==a.o;assert not sred(Es,Srel,1);assert str(Srel)==fixed['expected_'+fieldname+'_monic_s_relation']
  out={'actual_monic_field':str(fm),'all_field_inverse_checks':inverse_records,'actual_monic_E_s2':str(Es),'actual_B_mod_E':str(Br),'actual_final_monic_s_relation':str(Srel),'all_geometric_conjugates_covered':True}
  if fieldname=='F2':
   assert Srel==s-1;assert any(fmpq_mpoly(t,a.C)==s-1 for t in x['working_physical_unit_texts']);out.update(closed_AS_empty=True,contradiction='s-1=0 contradicts regular r-1 ASunit')
  else:
   Q=a.bound(fmpq_mpoly(x['actual_reference_x3_polynomial'],a.C));iq=inv_field(coefficient(a,Q,0,3));Xrel=sred(kred(a.pmul(iq,Q)),Srel,1);assert coefficient(a,Xrel,0,3)==a.o;assert str(Xrel)==fixed['expected_F12_monic_x3_relation'];assert all(not mo[1]for mo in Xrel.to_dict())
   P=a.bound(fmpq_mpoly(next(r for r in x['records']if r['owner']==12)['actual_primitive_x2_text'],a.C));reduced=sred(P,Srel,1);assert reduced.degrees()[0]<3;N=primitive(a,reduced);scale=reduced.leading_coefficient()/N.leading_coefficient();assert a.bound(N*scale)==reduced;assert str(N)==fixed['expected_F12_original_Nec12_primitive_field_image']
   W=a.bound(fmpq_mpoly(fixed['actual_F12_single_positive_QQ_x_k_one_weight'],a.C));Cf,Cx=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['actual_F12_full_positive_one_f_x3_corrections']];assert a.pmul(W,N)==a.bound(a.o+a.pmul(Cf,fm)+a.pmul(Cx,Xrel)),'full native QQ[x,k] positive ONE identity on all twelve roots'
   out.update(actual_monic_x3_relation=str(Xrel),actual_original_Nec12=str(P),actual_reduced_primitive_Nec12=str(N),actual_reduced_numeric_scale=str(scale),actual_single_positive_one_weight=str(W),actual_full_positive_one_f_x3_corrections=[str(Cf),str(Cx)],all_closed_F12_AS_empty_from_positive_ONE=True,closed_AS_empty=True)
  records.append(finish(a,st,out))
 return {'fresh_closed_sylvester_LC_support':syl,'all_two_closed_coefficient_algebra_replays':records,'all_closed_original_linear_LC_zero_AS_empty':True,'linear_leading_and_constant_are_AS_units_ONLY_AFTER_this_gate':True}

def final_positive_P(biv,closed,fixed):
 assert closed['all_closed_original_linear_LC_zero_AS_empty']
 st=time.monotonic();signal.alarm(120);a=arithmetic(('s','k'));s,k=a.C.gens();a.units=[fmpq_mpoly(t,a.C)for t in biv['working_parameter_AS_unit_texts']];rows={r['owner']:a.bound(fmpq_mpoly(r['actual_primitive_s_k_scalar'],a.C))for r in biv['records']};Torig=rows[16];T=a.bound(fmpq_mpoly(fixed['actual_final_low_P_AS_unit_target'],a.C));bridge=fixed['actual_final_low_P_positive_reduction_bridge'];V=a.bound(fmpq_mpoly(bridge['unit_4sminus1'],a.C));U=a.bound(fmpq_mpoly(bridge['extra_known_AS_unit'],a.C));scale=fmpq(bridge['numeric_scale']);a.unit(V);a.unit(U);assert Torig==a.bound(rows[6]+a.pmul(V,rows[12])+scale*a.pmul(a.pmul(V,U),T))
 S12,R,S6=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['actual_three_final_necessary_s_k_sources']];assert S12==rows[12]and S6==rows[6];numeric=fmpq(fixed['actual_final_common_R3_7_bridge']['numeric_combination_factor']);assert numeric;assert a.bound(rows[3]+rows[7])==a.bound(R*numeric)
 M=a.bound(fmpq_mpoly(fixed['actual_final_known_AS_unit_multiplier'],a.C));a.unit(M)
 # Audit the named structural product as well as its actual factor divisibility.
 Vs=s*(k**6+k**5+4*k**4+4*k**3+3*k*k-k)-(k*k-1)*(k**3-k*k+3*k-1);t=k*k+1;Delta=(1-s)*(t*t-4)-2*s*t;S=2*s*k*(k**3+2*k+1)-(k-1)*(k*k+3);E=fmpq_mpoly(closed['fresh_closed_sylvester_LC_support']['actual_closed_necessary_E6_B4'][0],a.C);atoms=[s,s-1,s+1,Vs,Delta,S,E]+[a.bound(fmpq_mpoly(v,a.C))for v in fixed['actual_final_known_AS_unit_multiplier_pure_kappa_atoms']];product=a.o
 for atom in atoms:a.unit(atom);product=a.pmul(product,atom)
 assert product==M
 weights=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['actual_three_fixed_QQ_s_k_positive_P_unit_weights']];lhs=a.z
 for N,W in zip([S12,R,S6],weights):lhs=a.bound(lhs+a.pmul(N,W))
 target=a.pmul(M,T);assert lhs==target,'three full QQ[s,k] weights give a proved P-AS-unit target'
 return finish(a,st,{'actual_P_unit_before_low_reduction':str(Torig),'actual_low_P_AS_unit_target':str(T),'full_low_P_positive_bridge':bridge,'actual_numeric_R3_7_bridge':fixed['actual_final_common_R3_7_bridge'],'actual_three_original_necessary_scalar_sources':list(map(str,[S12,R,S6])),'actual_three_fixed_QQ_positive_P_unit_weights':list(map(str,weights)),'actual_known_AS_unit_multiplier':str(M),'actual_full_positive_unit_target':str(target),'full_QQ_s_k_positive_P_unit_identity_exact':True,'entire_proper_regular_A0D1_original_AS_empty':True,'logical_bridge':'ActualPunit T_orig=S6+4(s-1)S12+4(s-1)U*scale*Tsmall, onlyprovenunitdivision. NecessitiesS3+S7=-6R,nonnumericfactorsNOTinverted. ThreefixedQQweights W12*S12+WR*R+W6*S6=M*Tsmall, MproductofprovedunitsincludingnewE6afterclosedLCgate. ContradictiononALLproperAS. No finitepoint sampling.'})
