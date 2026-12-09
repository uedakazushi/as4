from pathlib import Path
import json,itertools,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat,nmod_poly
st=time.monotonic();r=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_cubic_syzygy_structure_literal.json'));p=r['prime'];pc=fmpq_mpoly_ctx.get(('x','y','t'));point=r['point']
def ev(s):
 a=fmpq_mpoly(s,pc);return sum(int(c.numerator)*pow(int(c.denominator),-1,p)*2**e[0]*3**e[1]*7**e[2] for e,c in a.to_dict().items())%p
H=[nmod_mat([[ev(s) for s in flat[15*i:15*i+15]] for i in range(15)],p) for flat in r['pairings']];sv=[[ev(s) for s in row] for row in r['syzygies']];S=[nmod_mat([[sv[l][12*a+k] for l in range(15)] for a in range(15)],p) for k in range(12)];E=[H[1]*B for B in S];R=2*H[0]*H[1].inv();I=nmod_mat(15,15,p)
for j in range(15):I[j,j]=1
f=nmod_poly([-1,2,-3,1],p);roots=f.roots();assert sum(e for a,e in roots)==3;blocks=[];columns=[]
for root,mult in roots:
 root=int(root);A=R.transpose()-root*I;RR,rk=A.rref();assert rk==10;piv=[next(j for j in range(15) if RR[i,j]) for i in range(10)];free=[j for j in range(15) if j not in piv];M=nmod_mat(15,5,p)
 for k,j in enumerate(free):
  M[j,k]=1
  for i,l in enumerate(piv):M[l,k]=-RR[i,j]
 assert A*M==nmod_mat(15,5,p);B=[M.transpose()*B*M for B in E];linear=nmod_mat([[B[k][i,j] for k in range(12)] for i,j in itertools.combinations(range(5),2)],p);rank=int(linear.rank());blocks.append({'h_root':root,'basis_columns':[[int(M[i,j]) for i in range(15)] for j in range(5)],'linear_entry_support_rank':rank});columns.extend([[int(M[i,j]) for i in range(15)] for j in range(5)]);print('GF_SKEW5_BLOCK_VARIABLE_SUPPORT',root,rank,time.monotonic()-st,flush=True)
M=nmod_mat(columns,p).transpose();assert M.det();full=[M.transpose()*B*M for B in E]
assert all(not B[i,j] for B in full for i in range(15) for j in range(15) if i//5!=j//5)
report={'status':'GF_ONLY_SKEW5_BLOCK_PROFILE_NOT_UNIVERSAL_PFAFFIAN_PROOF','prime':p,'point':point,'blocks':blocks,'all12_matrices_three_block_diagonal':True,'seconds':time.monotonic()-st};Path('work/4752_skew_five_block_probe.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
