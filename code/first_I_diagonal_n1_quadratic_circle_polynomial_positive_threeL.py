"""Fresh constantQQ solve/replay of all six original PL components.

Use actual variable/equation labels of a totaldegree27 finite discovery;
all identities are then solved overQQ and replayed natively,not inferred.
2m cells per matrix,120s meaningfulstage/600s/2GiB;native24000degree/
40000bit/100kterms/1m coefficientpolynomialproducts.
"""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_mat,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/first_I_diagonal_n1_quadratic_circle_Pf_PL_source.json'));g=archive('research_inputs/first_I_diagonal_n1_quadratic_circle_polynomial_PL_actual_indices.json.gz');z=fmpq_poly([]);r=fmpq_poly([0,1]);q=r*(r+1)*(r*r+1)*(r**4-6*r*r+1);rows=[{tuple(m):fmpq_poly(list(map(fmpq,c)))for m,c in row}for row in s['actual_unit_normalized_original_Pf']];targets=[{tuple(m):fmpq_poly(list(map(fmpq,c)))for m,c in row}for row in s['actual_unit_normalized_original_P_L_components']];variables=[tuple(g['actual_variable_Pf_index_and_shift'][j])for j in g['source_square_variable_indices']];equations=[(tuple(m),k)for m,k in g['source_square_coefficient_equations']];N=len(variables);assert N==len(equations)and N*N<=2000000
 def coeff(i,shift,m,k):return rows[i].get(m,z)[k-shift]if k>=shift else fmpq(0)
 A=fmpq_mat([[coeff(i,shift,m,k)for i,shift in variables]for m,k in equations]);B=fmpq_mat([[(q*tar.get(m,z))[k]for tar in targets]for m,k in equations]);print('CIRCLE_CONSTANTQQ_TOTALDEGREE27_SYSTEM',N,'cells',N*N,'targets',len(targets),'seconds',time.monotonic()-st,flush=True);signal.alarm(120);X=A.solve(B,algorithm='dixon');print('CIRCLE_CONSTANTQQ_DIXON_FINISHED','seconds',time.monotonic()-st,flush=True);signal.alarm(120);W=[[z for row in rows]for tar in targets];bits=0
 for j,(i,shift)in enumerate(variables):
  for h in range(len(targets)):
   c=X[j,h];bits=max(bits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length());assert bits<=40000;W[h][i]+=fmpq_poly([0]*shift+[c])
 products=0;maxdegree=0;cols=[tuple(w.count(i)for i in range(7))for w in itertools.combinations_with_replacement(range(7),4)]
 for h,weights in enumerate(W):
  replay={}
  for weight,row in zip(weights,rows):
   if not weight:continue
   for m,c in row.items():
    products+=1;assert products<=1000000;v=weight*c;maxdegree=max(maxdegree,v.degree());assert v.degree()<=24000 and len(v.coeffs())<=100000;assert all(abs(int(a.numerator)).bit_length()<=40000 and int(a.denominator).bit_length()<=40000 for a in v.coeffs());replay[m]=replay.get(m,z)+v
  assert all(replay.get(m,z)==q*targets[h].get(m,z)for m in cols);assert time.monotonic()-st<600;print('CIRCLE_ORIGINAL_PL_COMPONENT_REPLAY_PASS',s['actual_L_component_labels'][h],'all210','seconds',time.monotonic()-st,'products',products,flush=True)
 out={'status':'EXACT_N1_QUADRATIC_CIRCLE_POLYNOMIAL_POSITIVE_ORIGINAL_PF_ALL_SIX_PL_COMPONENTS','q_coefficients':list(map(str,q.coeffs())),'q_factorization':'r*(r+1)*(r^2+1)*(r^2-2*r-1)*(r^2+2*r-1)','actual_L_component_labels':s['actual_L_component_labels'],'actual_positive_polynomial_weights':[[list(map(str,c.coeffs()))for c in row]for row in W],'all_six_times210_original_phase_polynomial_coefficients_replayed_exact':True,'candidate_matrix_dimension':N,'candidate_matrix_cells':N*N,'native_replay_products':products,'native_max_degree':maxdegree,'actual_max_weight_coefficient_bit_length':bits,'backend_internal_product_count':'Uninstrumented;candidateonly,freshnativefullcoefficientreplayisproof','seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_n1_quadratic_circle_polynomial_positive_threeL.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'products',products,flush=True);return out

if __name__=='__main__':run()
