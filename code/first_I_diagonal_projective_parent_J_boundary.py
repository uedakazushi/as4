"""Actual J transport eliminates the D=0 projective parent boundary."""
import functools,itertools,signal,time
import sympy as sp
from flint import fmpq,fmpq_mpoly
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,finish

def transport(source):
 st=time.monotonic();signal.alarm(120);K=Field(*sp.symbols('n t'));z,o=K.zero,K.one;n,t=map(K,K.parameters)
 def dec(c):
  p=lambda row:K.context.from_dict({tuple(m):fmpq(v)for m,v in row})
  return K(GaussianMultivariateFraction(K.native,p(c['real']),p(c['imag']),p(c['den'])))
 F=[[dec(c)for c in row]for row in source['actual_original_F']];G=[[dec(c)for c in row]for row in source['actual_constant_F_left_inverse']];B=[[dec(c)for c in row]for row in source['actual_original_twelve_C_source']];perm=[3,2,1,0]
 def mm(A,B):return [[sum((A[i][k]*B[k][j]for k in range(len(B))if A[i][k]and B[k][j]),z)for j in range(len(B[0]))]for i in range(len(A))]
 def tr(A):return list(map(list,zip(*A)))
 FJ=[F[4*perm[a]+perm[b]]for a,b in itertools.product(range(4),repeat=2)];R=mm(G,FJ);assert mm(F,R)==FJ;assert mm(R,R)==[[K(int(i==j))for j in range(12)]for i in range(12)];assert all(not R[i][j]for i in range(12)for j in range(12)if(i<6)!=(j<6));S=[row[:6]for row in R[:6]]
 expected=[[z]*6 for i in range(6)]
 for i,j,c in [(3,0,o),(1,1,o),(4,2,-o),(0,3,o),(2,4,-o),(5,5,o),(2,5,n),(4,5,n)]:expected[i][j]=c
 assert S==expected
 # Exact determinant by a finite permutation sum, not a numerical rank.
 det=z
 for p in itertools.permutations(range(6)):
  if all(S[i][p[i]]for i in range(6)):
   sign=(-1)**sum(p[i]>p[j]for i in range(6)for j in range(i+1,6));v=K(sign)
   for i in range(6):v*=S[i][p[i]]
   det+=v
 assert det==o
 pairs=list(itertools.combinations(range(12),2));free=source['actual_constant_free_C_entries'];changed=[];V=[[z]*12 for j in range(12)]
 for owner in range(12):
  C=[[z]*12 for j in range(12)]
  for q,(i,j)in enumerate(pairs):C[i][j]=B[q][owner];C[j][i]=-B[q][owner]
  CJ=mm(mm(R,C),tr(R));changed.append([CJ[i][j]for i,j in pairs])
  for h,q in enumerate(free):i,j=pairs[q];V[h][owner]=CJ[i][j]
 back=mm(B,V);assert back==tr(changed);assert mm(V,V)==[[K(int(i==j))for j in range(12)]for i in range(12)]
 assert time.monotonic()-st<120;signal.alarm(0)
 return {'actual_J_generator_permutation':perm,'actual_original_frame_J_change':[[encode(c)for c in row]for row in R],'actual_symmetric_six_J_change':[[encode(c)for c in row]for row in S],'actual_symmetric_J_determinant':encode(det),'actual_original_twelve_phase_J_change':[[encode(c)for c in row]for row in V],'all192_original_frame_covariance_entries_exact':True,'all792_original_cyclic_source_covariance_entries_exact':True,'frame_and_phase_J_are_involutions':True,'main_P_preserved_by_symmetric_block_congruence':True,'native_products':K.multiplications,'native_max_degrees':K.max_degrees,'seconds':time.monotonic()-st}

def universal_P_and_projective_parent(frame):
 st=time.monotonic();signal.alarm(120);a=arithmetic(('n',)+tuple('z'+str(j)for j in range(15)));n,*Z=a.C.gens();pairs=list(itertools.combinations(range(6),2));C=[[a.z]*6 for j in range(6)]
 for q,(i,j)in enumerate(pairs):C[i][j]=Z[q];C[j][i]=-Z[q]
 S=[[a.z]*6 for i in range(6)]
 for i,j,c in [(3,0,a.o),(1,1,a.o),(4,2,-a.o),(0,3,a.o),(2,4,-a.o),(5,5,a.o),(2,5,n),(4,5,n)]:S[i][j]=c
 def mm(A,B):return[[sum((a.pmul(A[i][k],B[k][j])for k in range(len(B))if A[i][k]and B[k][j]),a.z)for j in range(len(B[0]))]for i in range(len(A))]
 CJ=mm(mm(S,C),list(map(list,zip(*S))))
 def pf(M):
  @functools.cache
  def rec(ix):
   if not ix:return a.o
   return a.bound(sum(((-1)**(j+1)*a.pmul(M[ix[0]][ix[j]],rec(ix[1:j]+ix[j+1:]))for j in range(1,len(ix))),a.z))
  return rec(tuple(range(6)))
 P=pf(C);PJ=pf(CJ);assert PJ==P
 pfout=finish(a,st,{'actual_universal_original_symmetric_main_P':str(P),'actual_universal_reflected_symmetric_main_P':str(PJ),'all_universal_main_P_congruence_coefficients_exact':True})
 st=time.monotonic();signal.alarm(120);a=arithmetic(('u','A','C','D'));u,A,c,D=a.C.gens();v=[a.z,u,-a.o,a.z];e=[A,a.z,c,D];perm=frame['actual_J_generator_permutation'];Jv=[v[j]for j in perm];Je=[e[j]for j in perm];vprime=[a.z,a.o,-u,a.z];eprime=[D,a.z,a.pmul(u,c),A]
 assert Jv==[-h for h in vprime];assert [a.bound(Je[j]-a.pmul(c,vprime[j]))for j in range(4)]==eprime
 return {'universal_P':pfout,'parent_map':finish(a,st,{'actual_cleared_original_nil':list(map(str,v)),'actual_reflected_nil':list(map(str,Jv)),'actual_target_nil_at_u_inverse':list(map(str,vprime)),'actual_homogeneous_original_parent':list(map(str,e)),'actual_homogeneous_reflected_parent_after_nil_translation':list(map(str,eprime)),'actual_projective_parent_map':'(u;A,C,D) -> (1/u;D,u*C,A)','D_zero_A_nonzero_maps_to_A_zero_D_nonzero':True,'A_D_zero_is_previously_excluded_Bpoint':True,'ratio_unchanged_because_nil_scaling_and_e_mod_nil_preserve_products':True})}
