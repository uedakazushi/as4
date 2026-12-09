from pathlib import Path
import json,itertools,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();r=json.load(open('work/4755_universal_skew_block.json'));bc=fmpq_mpoly_ctx.get(('h','y','t'));pc=fmpq_mpoly_ctx.get(('x','y','t'));x,y,t=pc.gens();z=pc.constant(0);B=[[[fmpq_mpoly(s,bc) for s in row] for row in A] for A in r['coefficient_matrices']];maxh=int(max(e[0] for A in B for row in A for a in row for e in a.to_dict()))+2;tr=[pc.constant(3),y,y*y-2*x]
for j in range(3,maxh+1):tr.append(y*tr[-1]-x*tr[-2]+tr[-3])
forms=[]
for a,b in itertools.combinations(range(5),2):
 for j in range(3):forms.append([sum((c*tr[int(e[0])+j]*y**e[1]*t**e[2] for e,c in B[k][a][b].to_dict().items()),z) for k in range(12)])
p=1000000007
def ev(a):return sum(int(c.numerator)*pow(int(c.denominator),-1,p)*2**e[0]*3**e[1]*7**e[2] for e,c in a.to_dict().items())%p
M=nmod_mat([[ev(a) for a in row] for row in forms],p);R,rk=M.transpose().rref();assert rk==12;rows=[next(j for j in range(30) if R[i,j]) for i in range(12)];det=int(nmod_mat([[M[i,j] for j in range(12)] for i in rows],p).det());assert det
report={'status':'PASS_THREE_CONJUGATE_SKEW_BLOCK_LINEAR_ENTRIES_SPAN_ALL_TWELVE_VARIABLES','trace_form_order':'Tr(h^j B_ab), a<b lex,j0..2','trace_form_coefficients':[[str(a) for a in row] for row in forms],'positive_minor':{'prime':p,'point':[2,3,7],'rows':rows,'determinant':det},'proof':'Traces are sums of the three conjugate block entries with root powers. Twelve independent traces overF imply the thirty entries over splitting field spanFsplit[v]_1. Thus substitution from30free generic skew entries is surjective with18 independent linear kernel forms.','seconds':time.monotonic()-st};Path('work/4767_three_block_linear_support.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
