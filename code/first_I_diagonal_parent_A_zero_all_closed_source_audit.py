"""Audit the ALLclosed A0 seven-phase incidence reduction and actual beta.
No parent minor, C, k, or k^2+1 is declared invertible.
"""
import itertools,json,resource,signal,time
from flint import fmpq
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();z,o=a.Z,a.O;x=json.load(open(ROOT/'work/parent_A_zero_unit_source.json'));b=json.load(open(ROOT/'work/parent_A_zero_actual_nil_pairing.json'));q=json.load(open(ROOT/'work/parent_A_zero_seven_beta_Q_source.json'));M=[[a.decode(c)for c in row]for row in x['actual_original_parent_matrix_A_zero']];R=[[a.decode(c)for c in row]for row in x['actual_reduced_parent_matrix']];W=[[a.decode(c)for c in row]for row in x['actual_positive_original_parent_row_weights']]
 for i,j in itertools.product(range(12),repeat=2):assert a.total(a.mul(W[i][h],M[h][j])for h in range(12))==R[i][j],('ALL144_ORIGINAL_PARENT_ROW_IDENTITIES',i,j)
 # A unit-only inverse of W establishes equivalence of all original rows.
 G=[list(row)for row in W];V=[[o if i==j else z for j in range(12)]for i in range(12)];det=o;swaps=0
 for j in range(12):
  candidates=[]
  for i in range(j,12):
   if not G[i][j][0]:continue
   try:a.unit(G[i][j][0]);a.unit(G[i][j][1]);candidates.append(i)
   except AssertionError:pass
  assert candidates,('NO_UNIT_W_INVERSE_PIVOT',j);i=candidates[0]
  if i!=j:G[i],G[j]=G[j],G[i];V[i],V[j]=V[j],V[i];swaps+=1
  value=G[j][j];det=a.mul(det,value);iv=a.inv(value);G[j]=[a.mul(c,iv)for c in G[j]];V[j]=[a.mul(c,iv)for c in V[j]]
  for i in range(12):
   if i==j or not G[i][j][0]:continue
   factor=G[i][j];G[i]=[a.sub(c,a.mul(factor,d))for c,d in zip(G[i],G[j])];V[i]=[a.sub(c,a.mul(factor,d))for c,d in zip(V[i],V[j])]
 if swaps%2:det=a.neg(det)
 a.unit(det[0]);a.unit(det[1])
 for i,j in itertools.product(range(12),repeat=2):assert a.total(a.mul(V[i][h],W[h][j])for h in range(12))==(o if i==j else z)
 for i,j in itertools.product(range(12),repeat=2):assert a.total(a.mul(W[i][h],V[h][j])for h in range(12))==(o if i==j else z)
 piv=x['actual_pivot_columns'];free=x['actual_free_phase_columns'];NN=[[a.decode(c)for c in row]for row in q['actual_old12_from_seven_beta_phases']];beta=[(a.decode(c[0]),a.decode(c[1]))for c in b['actual_Bv_z_a_old12_phase_coefficients']];B=a.decode(q['actual_beta_real_unit_times_phase2']);a.unit(B[0]);a.unit(B[1]);assert all(a.add(r,s)==z for r,s in beta)
 for i,h in itertools.product(range(5),range(7)):assert a.total(a.mul(R[i][j],NN[j][h])for j in range(12))==z
 # Inverse coordinate extractor: six original free coordinates and b=beta/B.
 E=[[o if j==f else z for j in range(12)]for f in free];E[2]=[a.mul(c[0],a.inv(B))for c in beta]
 for i,j in itertools.product(range(7),repeat=2):assert a.total(a.mul(E[i][h],NN[h][j])for h in range(12))==(o if i==j else z)
 for i,j in itertools.product(range(12),repeat=2):
  discrepancy=a.sub(o if i==j else z,a.total(a.mul(NN[i][h],E[h][j])for h in range(7)))
  # beta substitution is a row transformation of the same five-row kernel.
  assert discrepancy==a.total(a.mul(a.sub(o if i==p else z,a.total(a.mul(NN[i][h],E[h][p])for h in range(7))),R[r][j])for r,p in enumerate(piv)),('ALL144_FULL_SEVEN_SOURCE_COVERAGE',i,j)
 dependency=[]
 for i,base in ((8,6),(11,9)):
  j=next(j for j in range(12)if R[base][j][0]);w=a.mul(R[i][j],a.inv(R[base][j]));a.unit(w[0]);a.unit(w[1]);assert all(a.mul(w,c)==d for c,d in zip(R[base],R[i]));dependency.append([i,base,a.encode(w)])
 assert all(not c[0]for i in (5,10)for c in R[i])
 # Literal phase change in 148 is exactly the globally unit change of 156.
 full=archive('certificates/first_I_diagonal_global_cyclic_source_unit_cover_n0_n1_boundary_and_n1_plus_i_parent_AS_atlas.json.gz')['fresh_final_actual_C_to_original_global_phase_unit_change']
 # Compare using polynomial encodings with the two physical parameters.
 key=next(k for k in full if 'actual_global_phase_change'==k)
 def dec2(c):
  def poly(tag):return a.C.from_dict({(m[0],m[1],0,0):fmpq(v)for m,v in c[tag]})
  assert not c['imag'];return a.norm(poly('real'),poly('den'))
 raw=[[a.decode(c)for c in row]for row in x['actual_original_phase_from_C_phase']];assert raw==[[dec2(c)for c in row]for row in full[key]]
 prior=archive('certificates/first_I_diagonal_minus_i_global_regular_marker_GL4_and_all_closed_six_phase_source_atlas.json.gz')['fresh_two_global_marker_component_sources']['linear']['regular_marker_source'];assert x['actual_original_C_basis']==[[[a.encode(dec2(c))for c in row]for row in cb]for cb in prior['actual_C_coefficient_basis']]
 assert raw==[[dec2(c)for c in row]for row in prior['original_global_phase_from_actual_C_phase']]
 H=[[a.decode(c)for c in row]for row in x['actual_descended_dual_rows_HN_A_zero']];dh=z
 for p in itertools.permutations(range(4)):
  term=o
  for i,j in enumerate(p):term=a.mul(term,H[i][j])
  if sum(p[i]>p[j]for i in range(4)for j in range(i+1,4))%2:term=a.neg(term)
  dh=a.add(dh,term)
 a.unit(dh[0]);a.unit(dh[1]);out={'status':'ALL_CLOSED_A0_SEVEN_PHASE_SOURCE_EQUIVALENCE_WITH_THREE_REMAINING_PARENT_ROWS_AND_ACTUAL_NONZERO_BETA_COORDINATE','actual_positive_parent_row_transformation_inverse':[[a.encode(c)for c in row]for row in V],'actual_parent_row_transformation_determinant':a.encode(det),'actual_remaining_parent_row_dependencies':dependency,'actual_seven_coordinate_extractor':[[a.encode(c)for c in row]for row in E],'actual_dual_frame_determinant':a.encode(dh),'actual_beta_equals_one_minus_i_times_workingunit_times_phase2':a.encode(B),'all144_parent_rows_and_both288_inverse_and144_source_coverage_and49_extractor_coefficients_exact':True,'literal_phase_change_agrees_with_allclosed156':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/parent_A_zero_all_closed_source_audit.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ALL_CLOSED_A0_SOURCE_AUDIT',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
