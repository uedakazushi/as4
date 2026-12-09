from pathlib import Path
import json,itertools,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();src=json.load(open('work/4745_universal_pairing_algebra.json'));lit=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_cubic_syzygy_structure_literal.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'));x,y,t=pc.gens();bc=fmpq_mpoly_ctx.get(('h','y','t'));h,Y,T=bc.gens();z=bc.constant(0);o=bc.constant(1);X=Y*h*h-h**3+1;p=1000000007;root=json.load(open('work/4752_skew_five_block_probe.json'))['blocks'][0]['h_root']
def matmul(A,B,zero):return [[sum((A[i][k]*B[k][j] for k in range(len(B))),zero) for j in range(len(B[0]))] for i in range(len(A))]
H0=[[fmpq_mpoly(s,pc) for s in lit['pairings'][0][15*i:15*i+15]] for i in range(15)];Adj=[[fmpq_mpoly(s,pc) for s in row] for row in src['inverse_numerator_matrix']];D=fmpq_mpoly(src['inverse_denominator'],pc);L=matmul(H0,Adj,pc.constant(0));A=[[2*L[j][i] for j in range(15)] for i in range(15)];d=max([max((ex[0] for ex in a.to_dict()),default=0) for row in A for a in row]+[max(ex[0] for ex in D.to_dict())])
def substitute(a):return sum((co*X**ex[0]*h**(d-ex[0])*Y**ex[1]*T**ex[2] for ex,co in a.to_dict().items()),z)
DD=substitute(D);A=[[substitute(a)-(h*DD if i==j else z) for j,a in enumerate(row)] for i,row in enumerate(A)]
def ev(a):return sum(int(c.numerator)*pow(int(c.denominator),-1,p)*pow(root,e[0],p)*3**e[1]*7**e[2] for e,c in a.to_dict().items())%p
G=nmod_mat([[ev(a) for a in row] for row in A],p);RR,rk=G.rref();assert rk==10;cols=[next(j for j in range(15) if RR[i,j]) for i in range(10)];free=[j for j in range(15) if j not in cols];GG=nmod_mat([[G[i,j] for i in range(15)] for j in cols],p);RR,rk=GG.rref();assert rk==10;rows=[next(j for j in range(15) if RR[i,j]) for i in range(10)];B=[[A[i][j] for j in cols]+[-A[i][j] for j in free] for i in rows];den=o
for k in range(10):
 candidates=[i for i in range(k,10) if B[i][k]];assert candidates;rr=min(candidates,key=lambda i:len(B[i][k].to_dict()))
 if rr!=k:B[k],B[rr]=B[rr],B[k]
 pivot=B[k][k]
 for i in range(10):
  if i==k:continue
  a=B[i][k]
  for j in range(15):
   if j==k:continue
   value=pivot*B[i][j]-a*B[k][j];B[i][j]=value//den;assert B[i][j]*den==value
  B[i][k]=z
 den=pivot;print('UNIVERSAL_CUBIC_EIGENBASIS_STEP',k,len(pivot.to_dict()),time.monotonic()-st,flush=True)
M=[[z for j in range(5)] for i in range(15)]
for k,j in enumerate(free):M[j][k]=den
for i,j in enumerate(cols):
 for k in range(5):M[j][k]=B[i][10+k]
assert matmul(A,M,z)==[[z]*5 for _ in range(15)]
for k in range(5):
 gcd=z
 for i in range(15):gcd=gcd.gcd(M[i][k])
 assert gcd
 for i in range(15):value=M[i][k];M[i][k]=value//gcd;assert M[i][k]*gcd==value
for k in range(5):
 scale=next(M[i][k].leading_coefficient() for i in range(15) if M[i][k])
 for i in range(15):M[i][k]=M[i][k]/scale
assert matmul(A,M,z)==[[z]*5 for _ in range(15)]
GM=nmod_mat([[ev(a) for a in row] for row in M],p);assert GM.rank()==5
report={'status':'PASS_UNIVERSAL_CUBIC_ROOT_EIGENSPACE_FIVE_POLYNOMIAL_BASIS','parameter_field':'QQ(h,y,t), x=y*h-h^2+h^-1','eigenvalue':'h for transpose(2H0 H1^-1)','operator_clear_h_power':int(d),'eigenbasis_columns':[[str(M[i][j]) for i in range(15)] for j in range(5)],'original_all15_equations_zero':True,'generic_independence_GF_rank':5,'selected_pivot_rows':rows,'selected_pivot_columns':cols,'parameter_finite_field_root':root,'seconds':time.monotonic()-st};Path('work/4753_universal_cubic_eigenblock.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
