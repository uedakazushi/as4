"""Allclosed rational-parent five source after proved ThreeL, n=1 retained.
Exact unit pivots, original top inverse, and constructed h1-plane split.
"""
import json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_linear_parent_nt_arithmetic import NTArithmetic,unit_frame

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=NTArithmetic();n,t=a.h,a.u;z,o=a.Z,a.O;pz,po=a.P0,a.P1;g=archive('certificates/first_I_diagonal_general_linear_parent_original_threeL_all_closed.json.gz');src=g['fresh_unit_n_reduced_phase_change_and_source'];old=g['fresh_reciprocal_all_n_original_seven_source'];L,M=[[a.decode(c)for c in row]for row in src['actual_cleared_preconditioned_L0_M_rows']];C=[[[a.decode(c)for c in co]for co in row]for row in src['actual_cleared_full_C_linear_coefficients']];D=a.decode(src['actual_common_D']);V=[[a.decode(c)for c in row]for row in src['actual_old_phase_from_new_V']];raw=[[a.pdecode(c)for c in row]for row in old['actual_original_global_phase_even_odd_rows']];a.unit(M[1][0]);a.unit(M[1][1]);a.unit(L[6][0]);a.unit(L[6][1]);assert M[6]==z
 free=[0,2,3,4,5];N=[[o if j==i else z for j in free]for i in range(7)]
 for k,j in enumerate(free):N[1][k]=a.neg(a.mul(M[j],a.inv(M[1])));N[6][k]=a.neg(a.mul(a.add(L[j],a.mul(L[1],N[1][k])),a.inv(L[6])))
 for row in (L,M):
  for k in range(5):assert a.total(a.mul(row[j],N[j][k])for j in range(7))==z
 A=[z for _ in range(7)];B=[z for _ in range(7)];A[6]=a.inv(L[6]);B[1]=a.inv(M[1]);B[6]=a.neg(a.mul(a.mul(L[1],a.inv(L[6])),a.inv(M[1])))
 for i in range(7):
  for j in range(7):assert a.sub(o if i==j else z,N[i][free.index(j)]if j in free else z)==a.add(a.mul(A[i],L[j]),a.mul(B[i],M[j]))
 C5=[[[a.total(a.mul(co[j],N[j][k])for j in range(7))for k in range(5)]for co in row]for row in C];VN=[[a.total(a.mul(V[i][j],N[j][k])for j in range(7))for k in range(5)]for i in range(7)];top=[[a.pscale(a.ptotal(a.pscale(raw[i][j],VN[j][k])for j in range(7)),D)for k in range(5)]for i in range(12)]
 # Use the global 12-source inverse, whose determinant is already a unit,
 # instead of choosing an unnecessary 5x5 original-top minor.
 signal.alarm(120);glob=archive('certificates/first_I_diagonal_global_cyclic_source_unit_cover_n0_n1_boundary_and_n1_plus_i_parent_AS_atlas.json.gz')['fresh_final_actual_C_to_original_global_phase_unit_change'];up=[po];U=(a.norm(t,a.C.constant(2)),a.norm(a.o,a.C.constant(2)))
 for k in range(32):up.append(a.pmult(up[-1],U))
 from flint import fmpq
 def nupoly(row):
  return a.ptotal(a.pscale(up[m[1]],a.poly(a.C.constant(fmpq(q))*n**m[0]))for m,q in row)
 def nude(c):
  assert not c['imag'];return a.pmult(nupoly(c['real']),a.pinv(nupoly(c['den'])))
 TT=[[nude(c)for c in row]for row in glob['actual_global_phase_change']];tr,tw,tp,tnorm=unit_frame(a,TT,unit_only=False);assert len(tp)==12;Ti=[[pz for _ in range(12)]for _ in range(12)]
 for k,j in enumerate(tp):Ti[j]=tw[k]
 for X,Y in ((TT,Ti),(Ti,TT)):
  for i in range(12):
   for j in range(12):assert a.ptotal(a.pmult(X[i][k],Y[k][j])for k in range(12))==(po if i==j else pz)
 a.unit(tnorm[0]);a.unit(tnorm[1])
 for row in Ti:
  for pair in row:
   for c in pair:a.unit(c[1])
 RB=[[a.decode(c)for c in row]for row in src['actual_left_inverse_R']];left=[[a.pscale(a.ptotal(a.pscale(Ti[k][j],RB[i][k])for k in range(12)),a.inv(D))for j in range(12)]for i in free]
 for i in range(5):
  for j in range(5):assert a.ptotal(a.pmult(left[i][k],top[k][j])for k in range(12))==(po if i==j else pz)
 # Literal h1 plane from the independent pole-free construction.
 hp=archive('certificates/first_I_diagonal_h1_flat_four_cover.json.gz')['original_polynomial_plane'];den=a.C.constant(0)
 for m,q in hp['common_denominator']:assert not any(m[2:]);den+=a.C.from_dict({tuple(m[:2]):fmpq(q)})
 a.unit(den);G=[]
 for row in hp['top_coordinate_numerators']:
  vals=[a.z for _ in range(3)]
  for m,q in row:
   assert sum(m[2:])==1;j=next(j for j,p in enumerate(m[2:])if p);vals[j]+=a.C.from_dict({tuple(m[:2]):fmpq(q)})
  G.append([(a.norm(v,den),z)for v in vals])
 W=[[a.ptotal(a.pmult(left[i][k],G[k][j])for k in range(12))for j in range(3)]for i in range(5)]
 for i in range(12):
  for j in range(3):assert a.ptotal(a.pmult(top[i][k],W[k][j])for k in range(5))==G[i][j],('H1_CONSTRUCTED_PLANE_ORIGINAL_PARENT_INCLUSION',i,j)
 Q=[top[i]for i in (4,5,11)]
 for i in range(3):
  for j in range(3):assert a.ptotal(a.pmult(Q[i][k],W[k][j])for k in range(5))==(po if i==j else pz)
 E=[[a.psub(po if i==j else pz,a.ptotal(a.pmult(W[i][k],Q[k][j])for k in range(3)))for j in range(5)]for i in range(5)];signal.alarm(120);er,ew,ep,enorm=unit_frame(a,E);assert len(ep)==2,('SPLIT_RESIDUAL_UNIT_RANK',ep);coord=Q+er[:2];cr,cw,cp,cnorm=unit_frame(a,coord);assert len(cp)==5,('COORDINATE_UNIT_NORM_RANK',cp);inverse=[[pz for _ in range(5)]for _ in range(5)]
 for k,j in enumerate(cp):inverse[j]=cw[k]
 for X,Y in ((coord,inverse),(inverse,coord)):
  for i in range(5):
   for j in range(5):assert a.ptotal(a.pmult(X[i][k],Y[k][j])for k in range(5))==(po if i==j else pz)
 new=[[[a.ptotal(a.pscale(inverse[k][j],co[k])for k in range(5))for j in range(5)]for co in row]for row in C5]
 for i in range(12):
  for j in range(12):
   for k in range(5):assert a.ptotal(a.pmult(new[i][j][l],coord[l][k])for l in range(5))==(C5[i][j][k],z)
 for row in N:
  for v in row:a.unit(v[1])
 a.unit(cnorm[0]);a.unit(cnorm[1]);assert cnorm==a.poly(16*(n+1)**2*t**4*(t*t-4)**6)
 out={'status':'ALL_CLOSED_GENERAL_LINEAR_PARENT_AFTER_THREEL_FIVE_SOURCE_H1_PLANE_SPLIT_AND_SFW_ELL_M_UNIT_COORDINATES','workingunit_order':list(map(str,a.units)),'free_seven_phase_indices':free,'actual_after_threeL_seven_to_five_kernel':[[a.encode(v)for v in row]for row in N],'actual_original_L0_M_rows':[[a.encode(v)for v in row]for row in (L,M)],'actual_positive_kernel_coverage_A_B_weights':[list(map(a.encode,row))for row in (A,B)],'all49_positive_seven_kernel_coverage_coefficients_exact':True,'actual_global12_phase_inverse_both_xi_components':[[a.pencode(v)for v in row]for row in Ti],'actual_global12_determinant_norm':a.encode(tnorm),'all288_global12_inverse_both_xi_coefficients_exact':True,'actual_original_C_five_source':[[[a.encode(v)for v in co]for co in row]for row in C5],'actual_original_top_five_source_both_xi_components':[[a.pencode(v)for v in row]for row in top],'actual_original_top_five_source_left_inverse':[[a.pencode(v)for v in row]for row in left],'actual_h1_constructed_plane_in_five_source':[[a.pencode(v)for v in row]for row in W],'actual_h1_plane_left_inverse_Q':[[a.pencode(v)for v in row]for row in Q],'actual_SFW_ell_m_coordinate_matrix':[[a.pencode(v)for v in row]for row in coord],'actual_SFW_ell_m_coordinate_inverse':[[a.pencode(v)for v in row]for row in inverse],'actual_coordinate_determinant_xi_norm':a.encode(cnorm),'actual_SFW_ell_m_C_source_both_xi_components':[[[a.pencode(v)for v in co]for co in row]for row in new],'all720_original_C_inverse_both_xi_coefficients_exact':True,'all36_original_constructed_plane_inclusion_both_xi_coefficients_exact':True,'all9_constructed_QW_split_both_xi_coefficients_exact':True,'all50_coordinate_inverse_both_xi_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st,'scope':'ALLclosed rationalparent n!=-1,0,3,regular t. n-1 NOTinverted. Source/constructedplane split only; AS=>lasttwophaseszero andconicnecessityNOTyetclaimed.'};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/linear_parent_after_threeL_five_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ALLCLOSED_LINEAR_PARENT_FIVE_SOURCE_H1_SPLIT_AND_UNIT_SFW_COORDINATES',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
