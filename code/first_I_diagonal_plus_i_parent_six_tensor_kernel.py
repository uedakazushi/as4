"""General parent source via four actual tensor coefficients, augmented solve.

Distinct from legacy Cfree phase solving. Returned coordinates retain
native100degree/40000bit/100000terms/1mproducts;120s/600s/2GiB.
All48 original parent and all36 projection identities must be exact.
Closed rank/pole coverage and Q/P exclusion remain separate obligations.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode,primitive
from first_I_reflected_regular_points import ROOT,archive


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=archive('certificates/first_I_diagonal_general_parent_indexed_rank_open_unique_rank4_ghost_and_Punit_AS_exclusion.json.gz')['fresh_actual_regular_tensor_source'];K=Field(*sp.symbols('n u A C'));z,o=K.zero,K.one
 def dec(c):
  def p(a):
   out={}
   for m,v in a:out[tuple(m[:4])]=out.get(tuple(m[:4]),fmpq(0))+fmpq(v)
   return K.context.from_dict(out)
  assert all(m[4]==0 for m,v in c['den']);return K(GaussianMultivariateFraction(K.native,p(c['real']),p(c['imag']),p(c['den'])))
 M=[[dec(c)for c in row]for row in r['actual_parent_matrix']];p=1009;vals=[2,3,2,7]
 old=archive('certificates/first_I_diagonal_minus_i_global_regular_marker_GL4_and_all_closed_six_phase_source_atlas.json.gz')['fresh_two_global_marker_component_sources']['linear']['regular_marker_source']
 def frame_dec(c):return dec({key:[[list(m)+[0,0,0],v]for m,v in c[key]]for key in['real','imag','den']})
 F=[[frame_dec(c)for c in row]for row in old['actual_descended_frame']];HN=[[dec(c)for c in row]for row in r['actual_descended_dual_rows_HN']];Cb=[[[dec(c)for c in row]for row in cb]for cb in r['actual_C_basis']];FH=[[sum((HN[a][i]*HN[b][j]*F[4*i+j][q]for i,j in itertools.product(range(4),repeat=2)if HN[a][i]and HN[b][j]and F[4*i+j][q]),z)for q in range(12)]for a,b in itertools.product(range(4),repeat=2)];sparse=[[(i,j,c)for i,row in enumerate(cb)for j,c in enumerate(row)if c]for cb in Cb];R=[];labels=[]
 for word in itertools.product(range(4),repeat=4):
  if word!=min(word[h:]+word[:h]for h in range(4)):continue
  a,b,c,d=word;co=[sum((FH[4*a+b][i]*v*FH[4*c+d][j]for i,j,v in row if FH[4*a+b][i]and FH[4*c+d][j]),z)for row in sparse]
  for part in['real','imag']:
   row=[K(GaussianMultivariateFraction(K.native,getattr(v,part),K.native.polynomial_zero,v.den))for v in co]
   if any(row):R.append(row);labels.append([list(word),part])
 def sample(c):
  pp=lambda a:sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*__import__('math').prod(pow(v,int(e),p)for v,e in zip(vals,m))for m,v in a.to_dict().items())%p
  den=pp(c.den);assert den;return(pp(c.real)+469*pp(c.imag))*pow(den,-1,p)%p
 RR,rk=nmod_mat([[sample(c)for c in row]for row in M],p).rref();assert rk==6;T,tr=nmod_mat([[sample(M[i][j])for i in range(12)]for j in range(12)],p).rref();assert tr==6;ms=[next(j for j in range(12)if T[i,j])for i in range(6)];rows=[M[j]for j in ms];rs=[];rank=6
 for j in sorted(range(len(R)),key=lambda j:sum(len(c.real.to_dict())+len(c.den.to_dict())for c in R[j])):
  row=R[j]
  ar=int(nmod_mat([[sample(c)for c in rr]for rr in rows+[row]],p).rank())
  if ar>rank:rows.append(row);rs.append(j);rank=ar
  if rank==12:break
 assert rank==12 and len(rs)==6;A=[primitive({j:c for j,c in enumerate(row+([z]*6 if i<6 else[K(int(h==i-6))for h in range(6)]))if c},K)[0]for i,row in enumerate(rows)];pivs=[]
 def score(c):return(len(c.real.to_dict())+len(c.imag.to_dict()),max(c.real.degrees()+c.imag.degrees()+c.den.degrees()))
 for k in range(12):
  _,i,col=min((score(c),i,j)for i in range(k,12)for j,c in A[i].items()if j<12 and j not in pivs and c);A[k],A[i]=A[i],A[k];pivs.append(col);a=A[k][col]
  for i in range(k+1,12):
   b=A[i].get(col,z)
   if b:
    rr={j:a*A[i].get(j,z)-b*A[k].get(j,z)for j in A[i].keys()|A[k].keys()};A[i]=primitive({j:c for j,c in rr.items()if c},K)[0]
  print('PLUS_I_PARENT_ACTUAL_TENSOR_KERNEL_FORWARD',k,'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True)
 B=[[z]*6 for j in range(12)]
 for k in range(11,-1,-1):
  col=pivs[k]
  for h in range(6):B[col][h]=(A[k].get(12+h,z)-sum((c*B[j][h]for j,c in A[k].items()if j<12 and j!=col),z))/A[k][col]
 assert all(not sum((M[i][j]*B[j][h]for j in range(12)),z)for i in range(12)for h in range(6));assert all(sum((R[rs[i]][j]*B[j][h]for j in range(12)),z)==int(i==h)for i in range(6)for h in range(6));out={'status':'EXACT_PLUS_I_PARENT_SIX_ACTUAL_TENSOR_SOURCE_ON_EXPLICIT_AUGMENTED_MINOR_OPEN','parameters':['n','u','A','C'],'actual_selected_parent_matrix_rows':ms,'actual_selected_tensor_projection_rows':rs,'actual_selected_tensor_projection_labels':[labels[j]for j in rs],'actual_C_phase_from_six_tensor_coefficients':[[encode(c)for c in row]for row in B],'actual_selected_tensor_projection_rows_exact':[[encode(c)for c in R[j]]for j in rs],'all72_actual_parent_kernel_entries_exact_zero':True,'all36_actual_tensor_projection_left_inverse_entries_exact_identity':True,'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_plus_i_parent_six_tensor_kernel.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run()
