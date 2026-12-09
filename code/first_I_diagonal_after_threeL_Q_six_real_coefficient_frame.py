"""Exact coefficient-field six-frame discovery, with pole audit (not allclosed necessity)."""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=json.load(open(ROOT/'work/after_threeL_original15Q_unit_primitive.json'));K=Field(*sp.symbols('r s'));r,s=map(K,K.parameters);z,o=K.zero,K.one;ctx=K.context;pol=lambda row:ctx.from_dict({tuple(m):fmpq(v)for m,v in row});elem=lambda p:K(GaussianMultivariateFraction(K.native,p,K.native.polynomial_zero,K.native.polynomial_one));Q=[[[elem(pol(co))for co in pair]for pair in row]for row in src['actual_two_y_component_polynomial_coefficients']];stack=[[pair[part]for pair in row]for row in Q for part in range(2)];p=1009;rv,sv=2,4
 def ev(c):
  def pp(a):return sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*pow(rv,m[0],p)*pow(sv,m[1],p)for m,v in a.to_dict().items())%p
  return pp(c.real)*pow(pp(c.den),-1,p)%p
 numeric=[[ev(c)for c in row]for row in stack];priority=sorted(range(30),key=lambda i:sum(len(c.real.to_dict())for c in stack[i]));R,rk=nmod_mat([numeric[i]for i in priority],p).transpose().rref();assert rk==6;chosen=[priority[next(j for j in range(30)if R[i,j])]for i in range(rk)];B=[stack[i]for i in chosen];RR,rk2=nmod_mat([numeric[i]for i in chosen],p).rref();columns=[next(j for j in range(15)if RR[i,j])for i in range(rk2)];assert rk2==6;A=[[row[j]for j in columns]+[K(int(i==j))for j in range(6)]for i,row in enumerate(B)];print('ACTUAL_Q_SIX_FRAME_INPUT',chosen,columns,flush=True)
 for col in range(6):
  candidates=[i for i in range(col,6)if A[i][col]];assert candidates;pivot=min(candidates,key=lambda i:len(A[i][col].real.to_dict())+len(A[i][col].den.to_dict()));A[col],A[pivot]=A[pivot],A[col];v=A[col][col];A[col]=[x/v for x in A[col]]
  for i in range(6):
   if i==col or not A[i][col]:continue
   v=A[i][col];A[i]=[a-v*b for a,b in zip(A[i],A[col])]
  print('Q_SIX_FRAME_NATIVE_PIVOT',col,'products',K.multiplications,'degrees',K.max_degrees,'seconds',time.monotonic()-st,flush=True)
 inverse=[row[6:]for row in A];canonical=[[sum((inverse[i][k]*B[k][j]for k in range(6)),z)for j in range(15)]for i in range(6)];assert all(canonical[i][j]==int(i==k)for i,k in itertools.product(range(6),repeat=2)for j in[columns[k]])
 for i,row in enumerate(stack):
  assert all(sum((row[columns[k]]*canonical[k][j]for k in range(6)),z)==row[j]for j in range(15)),i
 allpol=ctx.constant(1)
 for row in canonical:
  for c in row:allpol*=c.den//allpol.gcd(c.den)
 factors=[(str(f/f.leading_coefficient()),int(e))for f,e in allpol.factor()[1]];out={'status':'EXACT_RATIONAL_COEFFICIENT_FIELD_SIX_REAL_FRAME_OF_ORIGINAL_Q_EVEN_ODD_COMPONENTS','actual_original_phase_monomial_indices':src['actual_phase_monomial_indices'],'selected_real_component_row_indices':chosen,'selected_coefficient_columns':columns,'actual_canonical_real_six_quadrics':[[encode(c)for c in row]for row in canonical],'actual_all30_component_rows_six_coefficients':[[encode(row[j])for j in columns]for row in stack],'all450_original_component_span_coefficients_exact':True,'actual_canonical_frame_denominator_factors':factors,'source_original_Q_both_component_necessity':'NOTYET:needfield15originalQ(y)coeffmatrixunitminorleftinversebeforeindividualcomponentvanishingisused.','native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/after_threeL_Q_six_real_coefficient_frame.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_EXACT_Q_SIX_REAL_COEFFICIENT_FRAME','poles',factors,'products',K.multiplications,'degrees',K.max_degrees,'seconds',time.monotonic()-st,flush=True);return out
if __name__=='__main__':run()
