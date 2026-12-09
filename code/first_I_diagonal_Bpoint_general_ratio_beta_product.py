"""Exact original15Q expression for betaPlus*betaMinus on the Bpoint source.

Record all actual weight poles; no all-closed claim before covering them.
Native100/40000bit/100k terms/1mproducts;120s/600s/2GiB.
"""
import functools,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.loads((ROOT/'work/first_I_diagonal_Bpoint_general_ratio_kernel.json').read_text());src=archive('certificates/first_I_diagonal_general_parent_indexed_rank_open_unique_rank4_ghost_and_Punit_AS_exclusion.json.gz')['fresh_actual_regular_tensor_source'];K=Field(*sp.symbols('n u k'));z=K.zero;n,u,k=map(K,K.parameters);t=u+1/u
 def dec(c,trim=False):
  def pp(a):
   if trim:assert all(not any(m[2:])for m,v in a)
   return K.context.from_dict({(tuple(m[:2])+(0,)if trim else tuple(m)):fmpq(v)for m,v in a})
  return K(GaussianMultivariateFraction(K.native,pp(c['real']),pp(c['imag']),pp(c['den'])))
 B=[[dec(c)for c in row]for row in s['actual_kernel']['basis']];T=[[dec(c,True)for c in row]for row in src['original_phase_from_actual_C_phase']];raw=[[sum((T[i][j]*B[j][a]for j in range(12)if T[i][j]and B[j][a]),z)for a in range(6)]for i in range(12)];mons=list(itertools.combinations_with_replacement(range(6),2))
 def prod(a,b):return[a[i]*b[j]+(a[j]*b[i]if i!=j else z)for i,j in mons]
 @functools.cache
 def phaseprod(a,b):return prod(raw[a],raw[b])
 qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));texts=qd['known_six_quadrics']+[a['quadric']for a in qd['records']]+[qd['reflected_quadric']];Q=[]
 for index,text in enumerate(texts):
  row=[z]*21
  for m,c in fmpq_mpoly(text,qc).to_dict().items():
   a,b=[j for j,e in enumerate(m[:12])for unused in range(int(e))];coef=K(c)*n**int(m[12]+m[13])*t**int(m[14]);row=[v+coef*w for v,w in zip(row,phaseprod(min(a,b),max(a,b)))]
  Q.append(row);print('BPOINT_ORIGINAL_Q',index,'seconds',time.monotonic()-st,flush=True)
 beta=[[dec(c)for c in row]for row in s['actual_two_nil_pairing_rows_on_kernel']];target=prod(*beta);p=1009
 def ev(c):
  def pp(a):return sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*pow(2,m[0],p)*pow(3,m[1],p)*pow(2,m[2],p)for m,v in a.to_dict().items())%p
  d=pp(c.den);assert d;return(pp(c.real)+469*pp(c.imag))*pow(d,-1,p)%p
 R,r=nmod_mat([[ev(c)for c in row]for row in zip(*Q)],p).rref();rows=[next(j for j in range(15)if R[i,j])for i in range(r)];RR,rr=nmod_mat([[ev(Q[i][j])for j in range(21)]for i in rows],p).rref();assert r==rr;cols=[next(j for j in range(21)if RR[i,j])for i in range(r)];A=[[Q[i][j]for i in rows]+[target[j]]for j in cols]
 for j in range(r):
  i=next(i for i in range(j,r)if A[i][j]);A[j],A[i]=A[i],A[j];a=A[j][j];A[j]=[c/a for c in A[j]]
  for i in range(r):
   if i!=j and A[i][j]:a=A[i][j];A[i]=[c-a*d for c,d in zip(A[i],A[j])]
 W=[z]*15
 for j,i in enumerate(rows):W[i]=A[j][-1]
 assert all(sum((W[i]*Q[i][j]for i in range(15)),z)==target[j]for j in range(21));D=K.context.constant(1)
 for c in W:D=D*(c.den//D.gcd(c.den))
 poles=[(str(f/f.leading_coefficient()),int(e))for f,e in D.factor()[1]];out={'status':'EXACT_ORIGINAL_BPOINT_BETA_PRODUCT_IN_ORIGINAL15Q_WITH_RECORDED_POLES','parameters':['n','u','k'],'actual_original_phase_from_six_source':[[encode(c)for c in row]for row in raw],'degree2_phase_monomials':mons,'actual_original_fifteen_Q':[[encode(c)for c in row]for row in Q],'actual_beta_product_coefficients':list(map(encode,target)),'actual_original_fifteen_Q_weights':list(map(encode,W)),'all21_original_target_coefficient_identities_exact':True,'actual_final_weight_denominator_factors':poles,'selected_original_Q_rows':rows,'selected_phase_monomial_columns':cols,'native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_Bpoint_general_ratio_beta_product.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'poles',poles,'seconds',time.monotonic()-st,'products',K.multiplications,flush=True);return out

if __name__=='__main__':run()
