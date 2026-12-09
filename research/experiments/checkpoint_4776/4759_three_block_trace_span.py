from pathlib import Path
import json,time,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat,nmod_poly
st=time.monotonic();r=json.load(open('work/4756_universal_block_Pfaffian_span.json'));bc=fmpq_mpoly_ctx.get(('h','y','t'));pc=fmpq_mpoly_ctx.get(('x','y','t'));x,y,t=pc.gens();z=pc.constant(0);o=pc.constant(1);pf=[[fmpq_mpoly(s,bc) for s in col] for col in r['Pfaffian_quadric_coefficients']];maxh=int(max(e[0] for col in pf for a in col for e in a.to_dict()))+2;tr=[pc.constant(3),y,y*y-2*x]
for j in range(3,maxh+1):tr.append(y*tr[-1]-x*tr[-2]+tr[-3])
columns=[]
for i,col in enumerate(pf):
 for j in range(3):columns.append([sum((c*tr[int(e[0])+j]*y**e[1]*t**e[2] for e,c in a.to_dict().items()),z) for a in col])
p=1000000007;roots=[int(a) for a,m in nmod_poly([-1,2,-3,1],p).roots()];assert len(roots)==3

def mod(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
def ev(a):return sum(mod(c)*2**e[0]*3**e[1]*7**e[2] for e,c in a.to_dict().items())%p
def bh(a,root):return sum(mod(c)*pow(root,e[0],p)*3**e[1]*7**e[2] for e,c in a.to_dict().items())%p
for i,col in enumerate(pf):
 for j in range(3):
  for k,a in enumerate(col):assert ev(columns[3*i+j][k])==sum(pow(root,j,p)*bh(a,root) for root in roots)%p
G=nmod_mat([[ev(a) for a in col] for col in columns],p).transpose();R,rk=G.transpose().rref();assert rk==15;rows=[next(j for j in range(78) if R[i,j]) for i in range(15)];det=int(nmod_mat([[G[i,j] for j in range(15)] for i in rows],p).det());assert det
report={'status':'PASS_FIFTEEN_UNIVERSAL_TRACE_QUADRICS_IN_THREE_CONJUGATE_BLOCK_SPAN_GENERALLY_INDEPENDENT','trace_basis_order':'Tr(h^j Pf_i), i0..4,j0..2','trace_quadric_coefficients':[[str(a) for a in col] for col in columns],'positive_minor':{'prime':p,'point':[2,3,7],'coefficient_rows':rows,'determinant':det},'all_point_trace_values_equal_sum_over_all_three_roots':True,'characteristic_zero_span_proof':'All Pf_i belong to original Q15 span over K=F[h]/f by all5x78 QQ identities4756. Thus their traces Tr(h^j Pf_i) belong to Q15 span over F. The fifteen traces are independent by a nonzero15minor; hence equal Q15 span. After splitting K, traces are linear combinations of all3 conjugate Pf_i, while allconjugate Pf_i lie inQspan. Therefore Q15 ideal equals sumof3conjugate5Pfaffian ideals over the splitting field.','limitations':'Each skewblock has10 independent linear entries/height3. Height9 of sum, its free resolution and fulloriginalPf495source rank remain unproved.','seconds':time.monotonic()-st};Path('work/4759_three_block_trace_span.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
