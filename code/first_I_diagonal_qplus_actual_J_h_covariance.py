"""Actual generator reflection on global qplus phases and the h-zero n relation.

The literal triangular phase matrix is checked against all twelve original
raw phases. Its denominators and determinant are proved parameter units;
no unknown minor or its norm is inverted in this fixed computation.
"""
import hashlib,json,signal,time
from flint import fmpq,fmpq_mpoly
from first_I_reflected_regular_points import archive
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,finish
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from verify_first_I_diagonal_global_beta_unit_Q_P import CERT as BASE230
from verify_first_I_diagonal_projective_parent_AD_unit import CERT as BASE228
INPUT='research_inputs/first_I_diagonal_qplus_actual_J_four_phase_transport_literal_known_unit_matrix.json.gz'


def matched_ancestral_sources(previous):
 st=time.monotonic();signal.alarm(120);records=[];p=previous
 for revision in range(236,227,-1):
  choices=[key for key in p if key.startswith('fresh')and key.endswith('sha256')and not isinstance(p[key],dict)];assert len(choices)==1;key=choices[0];candidates=[name for name in p['pinned_inputs']if name.startswith('certificates/')];assert candidates;name=candidates[0];q=archive(name);h=hashlib.sha256(json.dumps(q,sort_keys=True,separators=(',',':')).encode()).hexdigest();assert h==p[key];records.append({'fresh_revision':revision,'matched_ancestor_path':name,'canonical_sha256':h});p=q
 assert records[5]['matched_ancestor_path']==BASE230 and records[7]['matched_ancestor_path']==BASE228
 signal.alarm(0);assert time.monotonic()-st<120
 return archive(BASE230),archive(BASE228),{'actual_fresh236_ancestral_hash_chain':records,'all_sources_matched_after_fresh236_whole_replay':True,'seconds':time.monotonic()-st}


def original_J_phase_covariance(old230,old228,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();c.a=a=arithmetic(('n','u','A','C','k'));n,u,A,C,k=a.C.gens();c.k=k;c.f=k*k+2*k-1;a.units=[u,u-1,u+1,u*u+1,A,n,n-1,n+1,n-3]
 source=old230['fresh_global_physical_AS_unit_phase_b_and_two_way_source_maps']['actual_original_raw_twelve_phase_map_in_x0_x1_x2_b'];R=[];reductions=[]
 for row in source:
  rr=[];qq=[]
  for text in row:
   P=a.bound(fmpq_mpoly(text,a.C));Q,S=divmod(P,c.f);assert a.bound(a.pmul(Q,c.f)+S)==P;rr.append(a.poly(S));qq.append(str(Q))
  assert sum(len(F[0].to_dict())for F in rr)<=100000;R.append(rr);reductions.append(qq)
 def reflected(F):
  def poly(P):
   if not P:return a.Z
   du=max([0]+[int(m[1])-int(m[3])for m in P.to_dict()]);dA=max([0]+[int(m[2])+int(m[3])for m in P.to_dict()]);Q=a.bound(a.C.from_dict({(int(m[0]),du+int(m[3])-int(m[1]),dA-int(m[2])-int(m[3]),int(m[3]),int(m[4])):v for m,v in P.to_dict().items()}));return a.norm(Q,a.bound(u**du*A**dA))
  P=poly(F[0]);Q=poly(F[1]);out=c.norm((a.pmul(P[0],Q[1]),a.pmul(P[1],Q[0])));a.unit(out[1]);return out
 RJ=[[reflected(F)for F in row]for row in R];T=[[c.norm((a.bound(fmpq_mpoly(P,a.C)),a.bound(fmpq_mpoly(D,a.C))))for P,D in zip(pp,dd)]for pp,dd in zip(fixed['actual_matrix_numerators'],fixed['actual_matrix_denominators'])];assert len(T)==4 and all(len(row)==4 for row in T)
 for row in T:
  assert sum(len(F[0].to_dict())for F in row)<=100000
  for F in row:a.unit(F[1])
 t=a.norm(u*u+1,u)
 def vpoly(terms):
  out=a.Z
  for mo,q in terms:
   F=a.poly(a.bound(a.C.constant(fmpq(q))*n**int(mo[0])))
   for _ in range(int(mo[1])):F=c.mul(F,t)
   out=c.add(out,F)
  return out
 ve=old228['fresh_actual_J_frame_and_all_original_phase_covariance']['actual_original_twelve_phase_J_change'];V=[]
 for row in ve:
  rr=[]
  for F in row:assert not F['imag'];assert vpoly(F['den'])==a.O;rr.append(vpoly(F['real']))
  V.append(rr)
 for i in range(12):
  for j in range(4):
   lhs=a.Z;rhs=a.Z
   for h in range(4):lhs=c.add(lhs,c.mul(RJ[i][h],T[h][j]))
   for h in range(12):rhs=c.add(rhs,c.mul(V[i][h],R[h][j]))
   assert not c.sub(lhs,rhs)[0]
 TJ=[[reflected(F)for F in row]for row in T]
 for i in range(4):
  for j in range(4):
   out=a.Z
   for h in range(4):out=c.add(out,c.mul(TJ[i][h],T[h][j]))
   assert out==(a.O if i==j else a.Z)
 # The displayed triangular pattern makes the determinant a literal product.
 assert all(not T[i][j][0]for i,j in [(0,1),(0,2),(0,3),(1,2),(3,0),(3,1),(3,2)])
 det=a.O
 for i in range(4):det=c.mul(det,T[i][i])
 assert det==a.poly(-u**31*A**19);a.unit(det[0])
 hold=[a.O,a.norm(u*(u*A+1),A*(u**4-1)),a.Z,a.norm(u*(A*A+2*u*A+1),2*A*(u**4-1))];hnew=list(map(reflected,hold));hs=a.poly(u**9*A**5);bs=a.poly(u**7*A**5)
 for j in range(4):
  out=a.Z
  for h in range(4):out=c.add(out,c.mul(hnew[h],T[h][j]))
  assert not c.sub(out,c.mul(hs,hold[j]))[0];assert T[3][j]==(bs if j==3 else a.Z)
 for F in [hs,bs]:a.unit(F[0]);a.unit(F[1])
 # X=x1 on h=0; Z=2X+b has the particularly simple reflected scale.
 xrow=[c.sub(T[1][j],c.mul(T[1][0],hold[j]))for j in range(4)];assert xrow==[a.Z,a.poly(u**7*A**3),a.Z,a.poly(a.bound(u**7*A**3*(1-A*A)/2))]
 zrow=[c.add(c.mul(a.poly(a.C.constant(2)),xrow[j]),T[3][j])for j in range(4)];assert zrow==[a.Z,a.poly(2*u**7*A**3),a.Z,a.poly(u**7*A**3)]
 return finish(a,st,{'actual_parameter_names':['n','u','A','C','k'],'actual_full_qplus_reduction_quotients_of_raw_phase_map':reductions,'actual_closed_original_raw_twelve_by_four_phase_map':[[a.encode(F)for F in row]for row in R],'actual_reflected_raw_twelve_by_four_phase_map':[[a.encode(F)for F in row]for row in RJ],'actual_literal_original_phase_J_transport':[[a.encode(F)for F in row]for row in T],'actual_reflected_phase_transport':[[a.encode(F)for F in row]for row in TJ],'all48_original_raw_phase_backmaps_native_exact':True,'all16_original_phase_involution_coefficients_native_exact':True,'actual_phase_transport_unit_determinant':a.encode(det),'actual_h_old':list(map(a.encode,hold)),'actual_h_new':list(map(a.encode,hnew)),'actual_h_unit_scale':a.encode(hs),'actual_b_unit_scale':a.encode(bs),'all4_h_and_b_covariance_coefficients_native_exact':True,'actual_X_on_h_zero_transport_row':list(map(a.encode,xrow)),'actual_Z_on_h_zero_transport_row':list(map(a.encode,zrow)),'h_zero_entire_original_AS_domain_is_preserved_by_actual_J':True,'logical_bridge':'Actual228generatorJpreservesoriginalcyclicsources/mainP/ASandparentmap(u,A,C)=(1/u,1/A,uC/A). Actual230globalfreefourrawphaseframes are related by full48nativecoefficientsRJ*T=V*R. LiteralTdenominatorsanddet=-u31A19areknownunits. Full16TJ*T=I provesallclosedinvolutionwithoutunknownminors. bnew=u7A5b,hnew=u9A5h, henceh/bmapsu²h/b. Onh0 Xnew=u7A3(X+(1-A²)b/2), Znew=u7A3ZforZ=2X+b. NoASunitclaimforZ.'})


def physical_parent_J_and_reflected_monic(previous):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();J=a.bound(r*n*n+((r+1)*l-r*r-4*r-1)*n+l*l-3*(r+1)*l+3*(r*r+r+1));H=a.bound((s-r)*(s-r*r)+s*r*l);a.units=[n,n-1,n+1,n-3,s,s-1,s+1,r,r-1,l,J,H,s-r]
 def trpoly(P):
  if not P:return a.Z
  ds=max(int(m[1])for m in P.to_dict());dr=max(int(m[2])+int(m[3])for m in P.to_dict());Q=a.bound(a.C.from_dict({(int(m[0]),ds-int(m[1]),dr-int(m[2])-int(m[3]),int(m[3]),int(m[4])):q for m,q in P.to_dict().items()}));return a.norm(Q,a.bound(s**ds*r**dr))
 def tr(F):
  P=trpoly(F[0]);Q=trpoly(F[1]);V=c.norm((a.pmul(P[0],Q[1]),a.pmul(P[1],Q[0])));a.unit(V[1]);return V
 assert tr(a.poly(J))==a.norm(J,r*r);assert tr(a.poly(H))==a.norm(H,s*s*r**3);assert tr(a.poly(r-s))==a.norm(-(r-s),r*s)
 for F in a.units:
  G=tr(a.poly(F));a.unit(G[1]);assert c.unit(G[0]);assert tr(G)==a.poly(F)
 N,D=a.decode(previous['fresh_three_n_leading_positive_QQ_unit_and_actual_monic_n_six']['actual_monic_n_six_reference_polynomial']);old=[a.norm(coefficient(a,N,0,j),D)for j in range(7)];new=list(map(tr,old));assert new[6]==old[6]==a.O
 for F,G in zip(old,new):assert tr(G)==F
 diff=[c.sub(G,F)for F,G in zip(old,new)];assert not diff[6][0]and diff[5][0];assert sum(len(F[0].to_dict())for F in diff)<=100000
 for F in diff:a.unit(F[1]);assert not any(int(m[0])for P in F for m in P.to_dict())
 return finish(a,st,{'actual_parameter_J':['n','1/s','1/r','l/r','k'],'actual_J_param_covariance':a.encode(tr(a.poly(J))),'actual_H_param_covariance':a.encode(tr(a.poly(H))),'actual_r_minus_s_covariance':a.encode(tr(a.poly(r-s))),'all13_proved_AS_parameter_unit_images_and_double_reflections_native_exact':True,'actual_original_monic_n_six_coefficients':list(map(a.encode,old)),'actual_reflected_monic_n_six_coefficients':list(map(a.encode,new)),'actual_difference_n_coefficients':list(map(a.encode,diff)),'actual_difference_n_degree':5,'actual_difference_leading_n5_coefficient':a.encode(diff[5]),'all7_actual_n_coefficient_reflection_involutions_native_exact':True,'actual_n_degree_five_necessary_relation_from_original_J':True,'closed_fixed_s_r_l_k_normalized_n_full_phase_fibre_length_at_most_ten_ON_nonzero_difference_n5_coefficient':True,'logical_bridge':'ActualJpreservesh0ASdomainandallprovedparameterunits; n unchanged and(s,r,l)=(1/s,1/r,l/r), k unchanged. Actual236monicn6nuatthereflectedparentthusnecessary. Full7coefficientreflection/involutionandnuJ-nuexact; n6cancelsandn5coefficientnonzeroaspolynomial. BothnuandnuJareORIGINALnecessaryrelations, withonlyprovedASunitdenominators. Onopenwheretheactualn5coefficientisnonzero, itsinverseexistsineachfixedbasefield, sofixed(n,allphase)necessaryfibrelength<=5*2=10. NOTdeclaredglobalASunit; itsclosedzeropartremainsOPEN. Fullh0oldbound12retained. NoZunit/ASsufficiency/globalASexclusionclaim.'})
