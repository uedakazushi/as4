"""Bpoint parent constraints at k=0,+1,-1 and actual nil pairings.

Try constant coefficient row identities (k+1)beta+=(lambda+)*M(k)
and(k-1)beta-=(lambda-)*M(k),checking every endpoint coefficient.
Native100/40000bit/100k terms/1mproducts;120s/600s/2GiB.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=archive('certificates/first_I_diagonal_general_parent_indexed_rank_open_unique_rank4_ghost_and_Punit_AS_exclusion.json.gz')['fresh_actual_regular_tensor_source'];pencil=archive('certificates/first_I_diagonal_parent_ratio_polynomial_minimal_basis_and_uniform_closed_ratio_ranks.json.gz')['fresh_right_polynomial_kernel'];old=archive('certificates/first_I_diagonal_minus_i_global_regular_marker_GL4_and_all_closed_six_phase_source_atlas.json.gz')['fresh_two_global_marker_component_sources']['linear']['regular_marker_source'];K=Field(*sp.symbols('n u'));z=K.zero
 def dec(c,selection=None):
  def pol(a):
   out={}
   for m,v in a:
    if selection is not None and tuple(m[2:])!=selection:continue
    assert selection is not None or not any(m[2:]);key=tuple(m[:2]);out[key]=out.get(key,fmpq(0))+fmpq(v)
   return K.context.from_dict(out)
  assert not any(any(m[2:])for m,v in c['den']);p=lambda a:K.context.from_dict({tuple(m[:2]):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,pol(c['real']),pol(c['imag']),p(c['den'])))
 Cb=[[[dec(c)for c in row]for row in cb]for cb in src['actual_C_basis']];F=[[dec(c)for c in row]for row in old['actual_descended_frame']];HN=[[dec(c,(0,0,0))for c in row]for row in src['actual_descended_dual_rows_HN']];FH=[[sum((HN[a][i]*HN[b][j]*F[4*i+j][q]for i,j in itertools.product(range(4),repeat=2)if HN[a][i]and HN[b][j]and F[4*i+j][q]),z)for q in range(12)]for a,b in itertools.product(range(4),repeat=2)];betas=[[sum((FH[4*v+2][a]*cb[a][b]*FH[4*v+3][b]for a,b in itertools.product(range(12),repeat=2)if FH[4*v+2][a]and cb[a][b]and FH[4*v+3][b]),z)for cb in Cb]for v in[0,1]];Ms=[[[dec(c,(0,1))for c in row]for row in pencil[key]]for key in['actual_M0','actual_M1']];p=1009
 def ev(c):
  pp=lambda a:sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*pow(2,int(m[0]),p)*pow(3,int(m[1]),p)for m,v in a.to_dict().items())%p
  d=pp(c.den);assert d;return(pp(c.real)+469*pp(c.imag))*pow(d,-1,p)%p
 results=[]
 for kval,indices in[(0,[0,1]),(1,[0]),(-1,[1])]:
  M=[[a+kval*b for a,b in zip(r0,r1)]for r0,r1 in zip(*Ms)];N=list(map(list,zip(*M)));targets=[betas[i]for i in indices];R,r=nmod_mat([[ev(c)for c in row]for row in N],p).rref();pv=[next(j for j in range(12)if R[i,j])for i in range(r)];RR,rr=nmod_mat([[ev(N[i][j])for i in range(12)]for j in pv],p).rref();assert r==rr;rows=[next(j for j in range(12)if RR[i,j])for i in range(r)];AA=[[N[i][j]for j in pv]+[t[i]for t in targets]for i in rows]
  for k in range(r):
   i=next(i for i in range(k,r)if AA[i][k]);AA[k],AA[i]=AA[i],AA[k];v=AA[k][k];AA[k]=[c/v for c in AA[k]]
   for i in range(r):
    if i!=k and AA[i][k]:
     v=AA[i][k];AA[i]=[a-v*b for a,b in zip(AA[i],AA[k])]
  W=[[z]*12 for _ in targets]
  for j,col in enumerate(pv):
   for h in range(len(targets)):W[h][col]=AA[j][r+h]
  assert all(sum((N[i][j]*W[h][j]for j in range(12)),z)==targets[h][i]for h in range(len(targets))for i in range(12));D=K.context.constant(1)
  for row in W:
   for c in row:D=D*(c.den//D.gcd(c.den))
  fac=[(str(f/f.leading_coefficient()),int(e))for f,e in D.factor()[1]];results.append({'k':kval,'nil_pairing_indices':indices,'actual_beta_rows':[list(map(encode,t))for t in targets],'actual_row_weights':[[encode(c)for c in row]for row in W],'all_original_coefficient_identities_exact':True,'actual_final_weight_denominator_factors':fac});print('BPOINT_SPECIAL_RATIO_PAIRING_IDENTITY',kval,'poles',fac,'seconds',time.monotonic()-st,flush=True)
 out={'status':'EXACT_ORIGINAL_BPOINT_THREE_SPECIAL_RATIO_NIL_PAIRING_ROW_IDENTITIES','parameters':['n','u'],'actual_Bpoint_parent_M0':[[encode(c)for c in row]for row in Ms[0]],'actual_Bpoint_parent_M1':[[encode(c)for c in row]for row in Ms[1]],'actual_two_nil_pairing_rows_beta':[[encode(c)for c in row]for row in betas],'special_ratio_identities':results,'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_Bpoint_special_ratio_nil_pairing_identities.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'products',K.multiplications,flush=True);return out

if __name__=='__main__':run()
