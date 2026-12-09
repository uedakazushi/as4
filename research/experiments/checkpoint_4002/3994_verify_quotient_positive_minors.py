from pathlib import Path
import json,gzip,itertools,functools,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_poly,nmod_mat
st=time.monotonic();C=fmpq_mpoly_ctx.get(('x','y','t'));Ad=json.loads(gzip.decompress(Path('work/3979_parsed_trace_functions.json.gz').read_bytes()));Td=json.loads(gzip.decompress(Path('work/3987_parsed_tangent_functions.json.gz').read_bytes()));A=[(fmpq_mpoly(n,C),fmpq_mpoly(d,C))for n,d in Ad['functions']];T=[(fmpq_mpoly(n,C),fmpq_mpoly(d,C))for n,d in Td['functions']];p=1009;pt=[2,3,7]
def ev(a):
 z=0
 for e,c in a.to_dict().items():
  cc=int(c.numerator)*pow(int(c.denominator),-1,p)%p
  for j,n in enumerate(e):cc=cc*pow(pt[j],int(n),p)%p
  z=(z+cc)%p
 return z
for n,d in A+T:assert ev(d)
aa=[ev(n)*pow(ev(d),-1,p)%p for n,d in A];tt=[ev(n)*pow(ev(d),-1,p)%p for n,d in T];assert aa==[int(s)for s in Path('work/3965_trace_probe.txt').read_text().splitlines()];assert tt==[int(s)for s in Path('work/3981_tangent_probe.txt').read_text().splitlines()];F=nmod_poly(aa[:6]+[1],p);AI=[nmod_poly(aa[6+6*i:12+6*i],p)for i in range(8)];TI=[nmod_poly(tt[6*i:6*i+6],p)for i in range(8)];setup=json.loads(Path('work/3988_kernel_setup.json').read_text());cc=[fmpq_mpoly(s,C)for s in setup['C_coefficients']];R=setup['pivot_four'];Cc=[[nmod_poly([],p)]*12 for _ in range(12)]
for k,(i,j)in enumerate(itertools.combinations(range(12),2)):
 z=sum((ev(co)*a for co,a in zip(cc[9*k:9*k+9],AI+[nmod_poly([1],p)])),nmod_poly([],p))%F;Cc[i][j]=z;Cc[j][i]=-z
M=nmod_mat(24,24,p)
for i in range(4):
 for j in range(4):
  for k in range(6):
   z=Cc[R[i]][R[j]]*nmod_poly([0]*k+[1],p)%F
   for l in range(6):M[6*i+l,6*j+k]=int(z[l])
unitdet=int(M.det());assert unitdet
@functools.cache
def mon(e):
 a,b=nmod_poly([1],p),nmod_poly([],p)
 for i,n in enumerate(e):
  for j in range(n):a,b=(a*AI[i])%F,(a*TI[i]+b*AI[i])%F
 return a,b
B=json.loads(Path('work/3958_Pzero_M4_closure.json').read_text())['quotient_basis_exponents'];cols=[]
for ex in B:
 z=mon(tuple(ex));cols.append([int(z[i][j])for i in range(2)for j in range(6)])
det=int(nmod_mat([[cols[j][i]for j in range(12)]for i in range(12)],p).det());assert det==405;rep={'status':'PASS_LITERAL_QUOTIENT_COEFFICIENTS_DENOMINATORS_AND_TWO_POSITIVE_MINORS','prime':p,'point':pt,'pivot_four':R,'unit_block_norm_determinant':unitdet,'surjectivity_basis_exponents':B,'surjectivity_determinant':det,'all102_rational_coefficient_denominators_nonzero':True,'actual_literal_proposals_equal_control_coefficients':True,'seconds':time.monotonic()-st};Path('work/3994_quotient_positive_minors.json').write_text(json.dumps(rep,indent=2)+'\n');print(rep)
