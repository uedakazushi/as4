"""Bounded constant-QQ solve and native replay of original Pf identities.

Finite discovery selects equation/variable labels only. A fresh QQ solve
and all phase/t-coefficient replay supply the characteristic-zero proof.
Every dense matrix <=2m cells; candidate solve120s, total600s, 2GiB.
Native polynomial replay <=1m products/24000 degree/40000 bit/100k terms.
"""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_mat,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 source=json.load(open(ROOT/'work/first_I_diagonal_n1_rational_descended_t_165Pf_PL_source.json'))
 guide=archive('research_inputs/first_I_diagonal_n1_rational_t_polynomial_PL_actual_indices.json.gz')
 D=guide['weight_degree'];assert D==7;z=fmpq_poly([]);t=fmpq_poly([0,1]);q=t*(t*t-4)*(t*t-2)
 rows=[{tuple(m):fmpq_poly(list(map(fmpq,c)))for m,c in row}for row in source['actual_unit_normalized_original_Pf']]
 targets=[{tuple(m):fmpq_poly(list(map(fmpq,c)))for m,c in row}for row in source['actual_unit_normalized_original_P_L0_L1']]
 variables=guide['source_square_variable_indices'];equations=[(tuple(m),k)for m,k in guide['source_square_coefficient_equations']];N=len(variables);assert N==len(equations)and N*N<=2000000
 def coeff(i,m,k):
  row,shift=divmod(i,D+1);k-=shift;return rows[row].get(m,z)[k]if k>=0 else fmpq(0)
 A=fmpq_mat([[coeff(i,m,k)for i in variables]for m,k in equations]);B=fmpq_mat([[(q*tar.get(m,z))[k]for tar in targets]for m,k in equations])
 print('N1_CONSTANT_QQ_POLYNOMIAL_WEIGHT_SYSTEM',N,'cells',N*N,'seconds',time.monotonic()-st,flush=True);signal.alarm(120)
 X=A.solve(B,algorithm='dixon');print('N1_CONSTANT_QQ_SOLVE_FINISHED','seconds',time.monotonic()-st,flush=True)
 signal.alarm(120);W=[[z for _ in rows]for _ in targets];maxbits=0
 for j,i in enumerate(variables):
  row,shift=divmod(i,D+1)
  for h in range(2):
   c=X[j,h];maxbits=max(maxbits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length());assert maxbits<=40000
   W[h][row]+=fmpq_poly([0]*shift+[c])
 products=0;maxdegree=0;monomials=[tuple(w.count(j)for j in range(7))for w in itertools.combinations_with_replacement(range(7),4)]
 for h,weights in enumerate(W):
  replay={}
  for weight,row in zip(weights,rows):
   if not weight:continue
   for m,c in row.items():
    products+=1;assert products<=1000000;v=weight*c;maxdegree=max(maxdegree,v.degree());assert v.degree()<=24000 and len(v.coeffs())<=100000
    for a in v.coeffs():assert abs(int(a.numerator)).bit_length()<=40000 and int(a.denominator).bit_length()<=40000
    replay[m]=replay.get(m,z)+v
  assert all(replay.get(m,z)==q*targets[h].get(m,z)for m in monomials)
  print('N1_POLYNOMIAL_WEIGHT_ALL210_COEFFICIENT_REPLAY_PASS',h,'seconds',time.monotonic()-st,'products',products,flush=True)
  assert time.monotonic()-st<600
 out={'status':'EXACT_N1_RATIONAL_T_POLYNOMIAL_POSITIVE_ORIGINAL_PF_TWO_PL_IDENTITIES','identity':'sum W_hi(t)*unit_normalized_original_Pf_i = q(t)*unit_normalized_original_P_Lh','q_coefficients':list(map(str,q.coeffs())),'q_factorization':'t*(t-2)*(t+2)*(t^2-2)','weight_max_degree':D,'actual_original_Pf_labels':source['actual_original_Pf_labels'],'actual_source_unit_factor_powers':source['actual_source_unit_factor_powers'],'actual_target_unit_factor_powers':source['actual_target_unit_factor_powers'],'actual_positive_polynomial_weights':[[list(map(str,c.coeffs()))for c in row]for row in W],'all_two_times210_original_phase_polynomial_coefficients_replayed_exact':True,'candidate_backend':'FLINT constantQQ Dixon solve;internal product count uninstrumented,candidate only until fresh native replay','candidate_matrix_dimension':N,'candidate_matrix_cells':N*N,'native_replay_products':products,'native_max_polynomial_degree':maxdegree,'weight_max_coefficient_bit_length':maxbits,'seconds':time.monotonic()-st}
 signal.alarm(0);(ROOT/'work/first_I_diagonal_n1_rational_t_polynomial_positive_threeL.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,flush=True);return out

if __name__=='__main__':run()
