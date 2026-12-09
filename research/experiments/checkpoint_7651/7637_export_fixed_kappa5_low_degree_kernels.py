from pathlib import Path
from flint import nmod_mat
import json,sys,time,hashlib
start=time.monotonic();P=int(sys.argv[1]);src=f'work/7632_fixed_kappa5_univariate_p{P}.json';D=json.load(open(src));C=D['positive_kernel'];assert D['kappa']==5 and C['degree']==4 and C['nullity']==154;nrow=len(D['word_rows']);N=nmod_mat(nrow*5,154,P)
for j,col in enumerate(C['canonical_rref_kernel']):
 for i,v in col:N[i,j]=v
records=[]
for degree in [0,1,2,3]:
 high=[i for i in range(nrow*5)if i%5>degree];Q=nmod_mat([[int(N[i,j])for j in range(154)]for i in high],P);G,dim=Q.nullspace();small=nmod_mat([[int(G[i,j])for j in range(dim)]for i in range(154)],P);A=N*small;indices=[w*5+a for w in range(nrow)for a in range(degree+1)];nv=len(indices)
 if dim:
  T=nmod_mat([[int(A[i,j])for i in indices]for j in range(dim)],P);R,rank=T.rref();assert rank==dim;canonical=[[[i,int(R[j,i])]for i in range(nv)if R[j,i]]for j in range(dim)]
 else:canonical=[]
 assert dim=={0:0,1:0,2:22,3:88}[degree];result=dict(status='FIXED_KAPPA5_LOW_DEGREE_UNIVARIATE_NECESSARY_CANONICAL_KERNEL',prime=P,specialization_kappa=5,degree=degree,word_rows=D['word_rows'],variables=nv,monomials=[[0,a]for a in range(degree+1)],nullity=dim,rank=nv-dim,canonical_rref_kernel=canonical,kernel_canonical_free_coordinate_rows=[c[0][0]for c in canonical],parent_fixed_degree4_kernel=src,parent_file_sha256=hashlib.file_digest(open(src,'rb'),'sha256').hexdigest(),scope='Fixed kappa5 only. Exact finite-field intersection with vanishing higher coefficients of the degree4 necessary kernel. Positive vectors need QQ reconstruction and full fixed-kappa validation; no all-kappa or classification claim.');out=Path(f'/tmp/as4-research/7637_fixed_kappa5_degree{degree}_p{P}.json');assert not out.exists();out.write_text(json.dumps(result,indent=2)+'\n');(Path('work')/out.name).symlink_to(out);records.append(dict(degree=degree,nullity=dim));print('FIXED_K5_CANONICAL_EXPORTED',P,degree,dim,flush=True)
Path(f'work/7637_fixed_kappa5_export_p{P}.json').write_text(json.dumps(dict(status='PASS_EXACT_FINITE_FIELD_LOW_DEGREE_KERNEL_INTERSECTIONS',prime=P,records=records,seconds=time.monotonic()-start),indent=2)+'\n')
