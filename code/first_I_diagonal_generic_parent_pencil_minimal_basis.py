"""Exact left/right polynomial minimal bases of the original parent pencil.

All scalar coefficients live in QQ(i)(n,u,A,C),never rational in k.
Native100/40000bit/100000terms/1mproducts;120s per stage/600s/2GiB.
"""
import json,resource,signal,time,sys
import sympy as sp
from flint import fmpq,nmod_mat
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_bounded_primitive_matrix_kernel import primitive_kernel
from first_I_reflected_regular_points import ROOT,archive


def run(side='right'):
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));assert side in['left','right'];src=archive('certificates/first_I_diagonal_general_parent_indexed_rank_open_unique_rank4_ghost_and_Punit_AS_exclusion.json.gz')['fresh_actual_regular_tensor_source'];K=Field(*sp.symbols('n u A C'));z,o=K.zero,K.one
 def dec(c,power=None):
  assert not c['imag']and all(m[4]==0 for m,v in c['den']);assert power is None or all(m[4]<=1 for m,v in c['real']);r={tuple(m[:4]):fmpq(v)for m,v in c['real']if power is None or m[4]==power};d={tuple(m[:4]):fmpq(v)for m,v in c['den']};return K(GaussianMultivariateFraction(K.native,K.context.from_dict(r),K.native.polynomial_zero,K.context.from_dict(d)))
 M0,M1=[[[dec(c,power)for c in row]for row in src['actual_parent_matrix']]for power in range(2)]
 if side=='left':M0,M1=[list(map(list,zip(*a)))for a in[M0,M1]]
 E0=primitive_kernel(M0,K,side+'_endpoint0');E1=primitive_kernel(M1,K,side+'_endpoint1');EC=primitive_kernel(M0+M1,K,side+'_common');assert E0['rank']==E1['rank']==8 and EC['rank']==10;U,V,G=E0['basis'],E1['basis'],EC['basis'];L1=[[sum((M1[i][j]*U[j][h]for j in range(12)),z)for h in range(4)]for i in range(12)];L0=[[sum((M0[i][j]*V[j][h]for j in range(12)),z)for h in range(4)]for i in range(12)];A1=[L1[i]+L0[i]for i in range(12)];C1=primitive_kernel(A1,K,side+'_linear_chain');Y1=C1['basis'];linear=[]
 for h in range(len(Y1[0])):linear.append([[sum((U[j][c]*Y1[c][h]for c in range(4)),z)for j in range(12)],[sum((V[j][c]*Y1[4+c][h]for c in range(4)),z)for j in range(12)]])
 C2=None;A2=None;quadratic=[]
 if side=='right':
  A2=[M0[i]+L1[i]+[z]*4 for i in range(12)]+[M1[i]+[z]*4+L0[i]for i in range(12)];C2=primitive_kernel(A2,K,side+'_quadratic_chain');Y2=C2['basis']
  for h in range(len(Y2[0])):quadratic.append([[sum((U[j][c]*Y2[12+c][h]for c in range(4)),z)for j in range(12)],[Y2[j][h]for j in range(12)],[sum((V[j][c]*Y2[16+c][h]for c in range(4)),z)for j in range(12)]])
 p=1009;vals=[2,3,3,5];kv=2
 def ev(c):
  pp=lambda a:sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*__import__('math').prod(pow(v,int(e),p)for v,e in zip(vals,m))for m,v in a.to_dict().items())%p
  den=pp(c.den);assert den;return(pp(c.real)+469*pp(c.imag))*pow(den,-1,p)%p
 def sample(chain):return[sum(ev(chain[a][j])*pow(kv,a,p)for a in range(len(chain)))%p for j in range(12)]
 def cost(ch):return sum(len(c.real.to_dict())+len(c.imag.to_dict())+len(c.den.to_dict())for row in ch for c in row)
 chains=[[[G[j][h]for j in range(12)]]for h in range(2)]
 for point in[[2,3,3,5],[2,3,2,7],[5,2,3,4],[2,4,5,3],[4,3,2,5]]:
  vals=point
  try:
   for ch in chains+linear+quadratic:
    for row in ch:
     for c in row:ev(c)
   break
  except(AssertionError,ValueError):continue
 else:raise AssertionError('No proper finite discovery seed for actual rational chain coefficients')
 selected_linear=[]
 for h in sorted(range(len(linear)),key=lambda h:cost(linear[h])):
  if int(nmod_mat([sample(c)for c in chains+[linear[h]]],p).rank())>len(chains):chains.append(linear[h]);selected_linear.append(h)
  if len(chains)==4:break
 selected_quadratic=[]
 if len(chains)<4:
  assert quadratic
  for h in sorted(range(len(quadratic)),key=lambda h:cost(quadratic[h])):
   if int(nmod_mat([sample(c)for c in chains+[quadratic[h]]],p).rank())>len(chains):chains.append(quadratic[h]);selected_quadratic.append(h)
   if len(chains)==4:break
 assert len(chains)==4;degrees=[len(c)-1 for c in chains];assert degrees==([0,0,1,2]if side=='right'else[0,0,1,1]);coeff=[[[ch[a][j]if a<len(ch)else z for a in range(3)]for ch in chains]for j in range(12)]
 for h in range(4):
  for power in range(4):
   for i in range(12):assert not(sum((M0[i][j]*coeff[j][h][power]for j in range(12)),z)if power<3 else z)+(sum((M1[i][j]*coeff[j][h][power-1]for j in range(12)),z)if power else z)
 leading=[[ch[-1][j]for ch in chains]for j in range(12)];RR,rk=nmod_mat([[ev(c)for c in row]for row in zip(*leading)],p).rref();assert rk==4;leadrows=[next(j for j in range(12)if RR[i,j])for i in range(4)];ldet=int(nmod_mat([[ev(leading[i][j])for j in range(4)]for i in leadrows],p).det());assert ldet
 def report(r):return{k:([[encode(c)for c in row]for row in v]if k=='basis'else v)for k,v in r.items()}
 phi0=None
 if side=='right':
  R0=list(map(dec,src['actual_tensor_projections'][0]));phi0=[[sum((R0[j]*coeff[j][h][power]for j in range(12)),z)for power in range(3)]for h in range(4)];assert all(not c for row in phi0[:3]for c in row);assert phi0[3][0]and phi0[3][1]==2*phi0[3][0]and phi0[3][2]==-phi0[3][0]
 out={'status':'EXACT_POLYNOMIAL_MINIMAL_BASIS_OF_ORIGINAL_PARENT_PENCIL_WITH_RATIO_INDEPENDENT_COEFFICIENT_DENOMINATORS','side':side,'parameters':['n','u','A','C'],'actual_M0':[[encode(c)for c in row]for row in M0],'actual_M1':[[encode(c)for c in row]for row in M1],'endpoint0_kernel':report(E0),'endpoint1_kernel':report(E1),'common_kernel':report(EC),'linear_chain_matrix':[[encode(c)for c in row]for row in A1],'linear_chain_kernel':report(C1),'quadratic_chain_matrix':None if A2 is None else[[encode(c)for c in row]for row in A2],'quadratic_chain_kernel':None if C2 is None else report(C2),'actual_polynomial_basis_coefficients':[[[encode(c)for c in co]for co in row]for row in coeff],'actual_column_degrees':degrees,'selected_linear_chains':selected_linear,'selected_quadratic_chains':selected_quadratic,'all192_original_polynomial_kernel_coefficient_equations_exact_zero':True,'actual_leading_coefficient_matrix':[[encode(c)for c in row]for row in leading],'proper_leading_rank4_minor':{'p':p,'parameters':vals,'rows':leadrows,'columns':list(range(4)),'nonzero_determinant':ldet},'actual_phi0_projection_coefficients':None if phi0 is None else[[encode(c)for c in row]for row in phi0],'right_phi0_formula':None if phi0 is None else'(1+2k-k2)*Gamma*fourth_phase;Gamma=phi0_projection_coefficients[3][0]','polynomial_module_basis_logic':'Leading columns form a basis of ker(M1). Cancel the leading coefficient of any polynomial kernel vector with shifted columns until degree<=1(right)or0(left). Exact low-degree kernel dimensions show the remaining vector is generated too. F[k]-independence follows from leading-column independence. The saturated kernel then has a basis of full column rank at every closed k.','native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/f'work/first_I_diagonal_generic_parent_pencil_{side}_minimal_basis.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],side,'degrees',degrees,'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,'leadingdet',ldet,flush=True);return out


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'right')
