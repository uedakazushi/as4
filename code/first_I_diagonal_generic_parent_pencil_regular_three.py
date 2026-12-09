"""Exact regular3 quotient of the original12 parent pencil,constant flags.

Right blocks have total rank3,left blocks rank2 at every k. The regular
quotient is represented in eigenvectors at k=1,1,-1. All scalar
coefficients independent of k. Native100/40000bit/100000terms/1mproducts;
120s stages/600s whole/2GiB. No closed parent-gate complement claim.
"""
import json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_bounded_primitive_matrix_kernel import primitive_kernel
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));rr=json.load(open(ROOT/'work/first_I_diagonal_generic_parent_pencil_right_minimal_basis.json'));ll=json.load(open(ROOT/'work/first_I_diagonal_generic_parent_pencil_left_minimal_basis.json'));K=Field(*map(sp.Symbol,rr['parameters']));z,o=K.zero,K.one
 def dec(c):
  p=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(c['real']),p(c['imag']),p(c['den'])))
 M0,M1=[[[dec(c)for c in row]for row in rr[key]]for key in['actual_M0','actual_M1']];RB=[[[dec(c)for c in co]for co in row]for row in rr['actual_polynomial_basis_coefficients']];LB=[[[dec(c)for c in co]for co in row]for row in ll['actual_polynomial_basis_coefficients']];assert rr['actual_column_degrees']==[0,0,1,2]and ll['actual_column_degrees']==[0,0,1,1]
 def col(B,j,a):return[B[i][j][a]for i in range(12)]
 def mv(M,v):return[sum((M[i][j]*v[j]for j in range(len(v))),z)for i in range(len(M))]
 def dot(a,b):return sum((v*w for v,w in zip(a,b)),z)
 SR=[col(RB,0,0),col(RB,1,0),col(RB,2,0),col(RB,2,1),col(RB,3,0),col(RB,3,1),col(RB,3,2)];TR=[mv(M1,col(RB,2,0)),mv(M1,col(RB,3,0)),mv(M1,col(RB,3,1))];SL=[col(LB,0,0),col(LB,1,0),col(LB,2,0),col(LB,2,1),col(LB,3,0),col(LB,3,1)];f=[[sum((LB[i][h][0]*M1[i][j]for i in range(12)),z)for j in range(12)]for h in[2,3]];assert all(not dot(l,t)for l in SL for t in TR);assert all(not dot(a,v)for a in f for v in SR);assert all(sum((LB[i][h][1]*M0[i][j]for i in range(12)),z)==-f[h-2][j]and not sum((LB[i][h][1]*M1[i][j]for i in range(12)),z)for h in[2,3]for j in range(12))
 Y=primitive_kernel(SL,K,'regular3_output_Y0');assert Y['rank']==6;Y0=Y['basis'];free=Y['free_columns'];tc=[[v[i]for v in TR]for i in free];assert all(sum((Y0[i][j]*tc[j][h]for j in range(6)),z)==TR[h][i]for i in range(12)for h in range(3));QK=primitive_kernel(list(map(list,zip(*tc))),K,'regular3_quotient_TR');assert QK['rank']==3;Q=list(map(list,zip(*QK['basis'])));EP=primitive_kernel([[a+b for a,b in zip(r0,r1)]for r0,r1 in zip(M0,M1)],K,'regular3_eigen_plus');EM=primitive_kernel([[a-b for a,b in zip(r0,r1)]for r0,r1 in zip(M0,M1)],K,'regular3_eigen_minus');assert EP['rank']==6 and EM['rank']==7
 p=1009;vals=[2,3,2,7]
 def ev(c):
  pp=lambda a:sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*__import__('math').prod(pow(v,int(e),p)for v,e in zip(vals,m))for m,v in a.to_dict().items())%p
  dd=pp(c.den);assert dd;return(pp(c.real)+469*pp(c.imag))*pow(dd,-1,p)%p
 plus=list(map(list,zip(*EP['basis'])));minus=list(map(list,zip(*EM['basis'])));all_vectors=SR+TR+SL+f+plus+minus+list(map(list,zip(*Y0)))+Q
 for point in[[2,3,2,7],[5,2,3,4],[2,4,5,3],[4,3,2,5],[2,3,3,5]]:
  vals=point
  try:
   for v in all_vectors:
    for c in v:ev(c)
   assert nmod_mat([[ev(c)for c in v]for v in SR],p).rank()==7;assert nmod_mat([[ev(c)for c in v]for v in TR],p).rank()==3;assert nmod_mat([[ev(c)for c in v]for v in SL],p).rank()==6;assert nmod_mat([[ev(c)for c in v]for v in f],p).rank()==2
   break
  except(AssertionError,ValueError):continue
 else:raise AssertionError('No proper finite flag seed')
 Xreg=[];selected=[];current=SR[:]
 for eig,candidates,count in[(1,plus,2),(-1,minus,1)]:
  chosen=0
  order=sorted(range(len(candidates)),key=lambda j:sum(len(c.real.to_dict())+len(c.imag.to_dict())+len(c.den.to_dict())for c in candidates[j]))
  for j in order:
   v=candidates[j]
   if nmod_mat([[ev(c)for c in w]for w in current+[v]],p).rank()>len(current):current.append(v);Xreg.append(v);selected.append([eig,j]);chosen+=1
   if chosen==count:break
  assert chosen==count
 assert len(current)==10 and all(not dot(a,v)for a in f for v in Xreg);images=[[mv(M,v)for v in Xreg]for M in[M0,M1]]
 for im in images:
  for v in im:assert all(not dot(l,v)for l in SL)
 A=[]
 for im in images:
  coords=[[v[i]for v in im]for i in free];A.append([[sum((Q[i][j]*coords[j][h]for j in range(6)),z)for h in range(3)]for i in range(3)])
 assert all(A[0][i][j]==-selected[j][0]*A[1][i][j]for i in range(3)for j in range(3));regular_det=int(nmod_mat([[ev(c)for c in row]for row in A[1]],p).det());assert regular_det
 def witness(vectors):
  R,rank=nmod_mat([[ev(c)for c in v]for v in vectors],p).rref();cols=[next(j for j in range(len(vectors[0]))if R[i,j])for i in range(rank)];assert rank==len(vectors);det=int(nmod_mat([[ev(v[j])for j in cols]for v in vectors],p).det());assert det;return{'vector_indices':list(range(len(vectors))),'coordinate_indices':cols,'det_mod_p':det}
 def report(r):return{k:([[encode(c)for c in row]for row in v]if k=='basis'else v)for k,v in r.items()}
 out={'status':'EXACT_CONSTANT_FLAG_REGULAR_THREE_PENCIL_IS_DIAGONAL_K_MINUS1_K_MINUS1_K_PLUS1_UP_TO_RATIO_INDEPENDENT_ISOMORPHISMS','parameters':rr['parameters'],'actual_right_chain_coefficient_space_basis':[list(map(encode,v))for v in SR],'actual_right_chain_image_basis':[list(map(encode,v))for v in TR],'actual_left_chain_coefficient_space_basis':[list(map(encode,v))for v in SL],'actual_constant_left_functionals_f':[list(map(encode,v))for v in f],'all_right_images_annihilated_by_left_coefficients_exact':True,'all_right_coefficients_annihilated_by_f_exact':True,'all_left_last_coefficient_actions_M0_minusf_M1zero_exact':True,'output_Y0_kernel':report(Y),'TR_quotient_kernel':report(QK),'actual_output_quotient_projection':[[encode(c)for c in row]for row in Q],'eigen_plus_kernel':report(EP),'eigen_minus_kernel':report(EM),'actual_regular_input_basis':[list(map(encode,v))for v in Xreg],'selected_regular_eigenvectors':selected,'actual_regular_pencil_constant_matrix':[[encode(c)for c in row]for row in A[0]],'actual_regular_pencil_leading_matrix':[[encode(c)for c in row]for row in A[1]],'all9_regular_eigen_coefficient_identities_A0_equals_minusA1_diag_1_1_minus1_exact':True,'proper_finite_flag_witnesses':{'p':p,'parameters':vals,'right_coeff_rank7':witness(SR),'right_image_rank3':witness(TR),'left_coeff_rank6':witness(SL),'f_rank2':witness(f),'input_X0_rank10':witness(current),'regular_leading_3det':regular_det},'uniform_ratio_rank_formula':'On the ratio-independent coefficient open preserving all displayed source/flag ranks and denominators,rankM(k)=3right+2left+rank(A1*diag(k-1,k-1,k+1))=8 for k!=+-1,6 for k1,7 for k-1. No other ratio exception remains on this parent coefficient open.','native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/first_I_diagonal_generic_parent_pencil_regular_three.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,'regularleadingdet',regular_det,flush=True);return out


if __name__=='__main__':run()
