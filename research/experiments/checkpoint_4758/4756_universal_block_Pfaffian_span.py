from pathlib import Path
import json,itertools,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();r=json.load(open('work/4755_universal_skew_block.json'));bc=fmpq_mpoly_ctx.get(('h','y','t'));h,y,t=bc.gens();z=bc.constant(0);o=bc.constant(1);X=y*h*h-h**3+1;blocks=[[[fmpq_mpoly(s,bc) for s in row] for row in A] for A in r['coefficient_matrices']];pairs=list(itertools.combinations_with_replacement(range(12),2));pi={w:i for i,w in enumerate(pairs)}
def linprod(A,B):
 C=[z]*78
 for i,a in enumerate(A):
  if not a:continue
  for j,b in enumerate(B):
   if b:C[pi[tuple(sorted((i,j)))]]+=a*b
 return C
pf=[]
for i in range(5):
 a,b,c,d=[j for j in range(5) if j!=i];P=[((-1)**i)*(u-v+w) for u,v,w in zip(linprod([B[a][b] for B in blocks],[B[c][d] for B in blocks]),linprod([B[a][c] for B in blocks],[B[b][d] for B in blocks]),linprod([B[a][d] for B in blocks],[B[b][c] for B in blocks]))];pf.append(P)
# Remove common scalar polynomial factors only after exact coefficient division.
for j,col in enumerate(pf):
 g=z
 for a in col:g=g.gcd(a)
 assert g
 pf[j]=[a//g for a in col];assert all(b*g==a for a,b in zip(col,pf[j]))
pc=fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(12))+('x','y','t'));parent=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));Q=[fmpq_mpoly(s,pc) for s in parent['known_six_quadrics']+[a['quadric'] for a in parent['records']]+[parent['reflected_quadric']]];dq=int(max(ex[12] for q in Q for ex in q.to_dict()));columns=[]
for q in Q:
 col=[z]*78
 for ex,c in q.to_dict().items():w=tuple(i for i in range(12) for _ in range(ex[i]));assert len(w)==2;col[pi[w]]+=c*X**ex[12]*h**(dq-ex[12])*y**ex[13]*t**ex[14]
 columns.append(col)
A=[[columns[j][i] for j in range(15)] for i in range(78)];p=1000000007;at=r['positive_ten_form_minor'];root=at['h_root']
def ev(a):return sum(int(c.numerator)*pow(int(c.denominator),-1,p)*pow(root,e[0],p)*3**e[1]*7**e[2] for e,c in a.to_dict().items())%p
# Order candidate rows by exact term count to encourage sparse selected squares.
order=sorted(range(78),key=lambda i:sum(len(a.to_dict()) for a in A[i]));G=nmod_mat([[ev(A[i][j]) for i in order] for j in range(15)],p);RR,rk=G.rref();assert rk==15;rows=[order[next(j for j in range(78) if RR[i,j])] for i in range(15)];B=[A[i][:]+[pf[j][i] for j in range(5)] for i in rows];den=o
for k in range(15):
 candidates=[i for i in range(k,15) if B[i][k]];assert candidates;rr=min(candidates,key=lambda i:len(B[i][k].to_dict()))
 if rr!=k:B[k],B[rr]=B[rr],B[k]
 pivot=B[k][k]
 for i in range(15):
  if i==k:continue
  a=B[i][k]
  for j in range(20):
   if j==k:continue
   value=pivot*B[i][j]-a*B[k][j];B[i][j]=value//den;assert B[i][j]*den==value
  B[i][k]=z
 den=pivot;print('BLOCK_PFAFFIAN_MEMBERSHIP_ELIMINATION',k,len(pivot.to_dict()),time.monotonic()-st,flush=True)
num=[[B[i][15+j] for j in range(5)] for i in range(15)];assert den
for j in range(5):
 for i in range(78):assert sum((A[i][k]*num[k][j] for k in range(15)),z)==den*pf[j][i],('QQ_BLOCK_PFAFFIAN_MEMBERSHIP_FAILURE',j,i)
 print('PASS_ALL78_QQ_BLOCK_PFAFFIAN_COEFFICIENTS',j,time.monotonic()-st,flush=True)
report={'status':'PASS_UNIVERSAL_CUBIC_ROOT_FIVE_SKEW_PFAFFIANS_IN_ORIGINAL_FIFTEEN_QUADRIC_SPAN','parameter_field':'QQ(h,y,t), x=y*h-h^2+h^-1','Q_clear_h_power':dq,'Pfaffian_quadric_coefficients':[[str(a) for a in col] for col in pf],'membership_denominator':str(den),'membership_numerators':[[str(a) for a in row] for row in num],'all5_times78_QQ_polynomial_coefficient_identities_zero':True,'Q_rank_positive_GF':15,'seconds':time.monotonic()-st};Path('work/4756_universal_block_Pfaffian_span.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
