from pathlib import Path
import json,time,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();lit=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_cubic_syzygy_structure_literal.json'));r=json.load(open('work/4754_simplified_eigenbasis.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'));zero=pc.constant(0);bc=fmpq_mpoly_ctx.get(('h','y','t'));h,y,t=bc.gens();z=bc.constant(0);X=y*h*h-h**3+1;M=[[fmpq_mpoly(r['eigenbasis_columns'][j][i],bc) for j in range(5)] for i in range(15)];sy=[[fmpq_mpoly(s,pc) for s in row] for row in lit['syzygies']];H=[[fmpq_mpoly(s,pc) for s in lit['pairings'][1][15*i:15*i+15]] for i in range(15)]
def mul(A,B,zero):return [[sum((A[i][k]*B[k][j] for k in range(len(B))),zero) for j in range(len(B[0]))] for i in range(len(A))]
S=[[[sy[l][12*a+k] for l in range(15)] for a in range(15)] for k in range(12)];E=[mul(H,A,zero) for A in S];d=int(max((e[0] for A in E for row in A for a in row for e in a.to_dict()),default=0))
def sub(a):return sum((c*X**e[0]*h**(d-e[0])*y**e[1]*t**e[2] for e,c in a.to_dict().items()),z)
MT=list(map(list,zip(*M)));blocks=[mul(mul(MT,[[sub(a) for a in row] for row in A],z),M,z) for A in E];g=z
for B in blocks:
 for row in B:
  for a in row:g=g.gcd(a)
assert g
for k,B in enumerate(blocks):
 for i in range(5):
  for j in range(5):a=B[i][j];B[i][j]=a//g;assert B[i][j]*g==a
for B in blocks:assert all(B[i][j]==-B[j][i] for i in range(5) for j in range(5))
p=1000000007;root=json.load(open('work/4752_skew_five_block_probe.json'))['blocks'][0]['h_root']
def ev(a):return sum(int(c.numerator)*pow(int(c.denominator),-1,p)*pow(root,e[0],p)*3**e[1]*7**e[2] for e,c in a.to_dict().items())%p
pairs=list(itertools.combinations(range(5),2));G=nmod_mat([[ev(blocks[k][i][j]) for k in range(12)] for i,j in pairs],p);R,rk=G.rref();assert rk==10;cols=[next(j for j in range(12) if R[i,j]) for i in range(10)];det=int(nmod_mat([[G[i,j] for j in cols] for i in range(10)],p).det());assert det
report={'status':'PASS_UNIVERSAL_CUBIC_ROOT_SKEW5_BLOCK_TEN_INDEPENDENT_LINEAR_FORMS','parameter_field':'QQ(h,y,t), x=y*h-h^2+h^-1','coefficient_matrices':[[[str(a) for a in row] for row in B] for B in blocks],'common_polynomial_factor_removed':str(g),'x_substitution_clear_h_power':d,'entry_pair_order':pairs,'positive_ten_form_minor':{'prime':p,'h_root':root,'y':3,'t':7,'variable_columns':cols,'determinant':det},'seconds':time.monotonic()-st};Path('work/4755_universal_skew_block.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
