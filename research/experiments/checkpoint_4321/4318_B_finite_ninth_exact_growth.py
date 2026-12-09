from pathlib import Path
import json,time,itertools
from flint import fmpq,fmpq_poly,fmpq_mat,nmod_mat
p=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_generic_constructed_Koszul.py');s=p.read_text();a=s.index('def run_branch');b=s.index('reports=[run_branch');body=s[a:b];body=body[:body.index('    prime=')]+"    return locals()\n";ns={'__file__':str(p.resolve())};exec(compile(s[:a]+body,'finite_ninth_original_source_prefix','exec'),ns);d=ns['run_branch']('quadratic');B=d['B'];F=d['F'];R=d['R'];C=d['C'];frame=d['frame'];n=B(__import__('sympy').Symbol('n'));G=fmpq_poly([1,0,0,3]);begin=time.monotonic()
def redpoly(p):return fmpq_poly([fmpq(p.to_dict().get((j,),0))for j in range(int(p.degrees()[0])+1)])
def red(v):
 den=redpoly(v.den);dd,iv,unused=den.xgcd(G);assert dd==1;return (redpoly(v.real)*iv)%G,(redpoly(v.imag)*iv)%G
weights=[0,-1,2,1];W=[]
for i,j,k,l in itertools.product(range(4),repeat=4):
 v=sum((R[4*i+j][a]*frame[4*k+l][a]for a in range(6)),F.zero)
 # Use the full C*frame product, not only the first six relation columns.
 v=sum((sum((frame[4*i+j][a]*C[a][b]for a in range(12)),F.zero)*frame[4*k+l][b]for b in range(12)),F.zero)
 assert not v.a.b and not v.b.b;vv=v.a.a+(3*n/14)*v.b.a;rr,ii=red(vv*n**(-sum(weights[a]for a in [i,j,k,l])));assert rr.degree()<=0 and ii.degree()<=0,(i,j,k,l,rr,ii);W.append((rr[0],ii[0]))
print('EXACT_CUBIC_AND_GAUSSIAN_DESCENT_CONSTANT_TENSOR_READY',time.monotonic()-begin,flush=True);prime=1009;im=469;M=nmod_mat([[(int(W[16*i+j][0].numerator)*pow(int(W[16*i+j][0].denominator),-1,prime)+im*int(W[16*i+j][1].numerator)*pow(int(W[16*i+j][1].denominator),-1,prime))%prime for j in range(16)]for i in range(16)],prime);E,rk=M.rref();assert rk==6;cols=[next(j for j in range(16)if E[i,j])for i in range(6)];rels=[[W[16*i+j]for i in range(16)]for j in cols]
def qrank(rows):
 nr=len(rows);nc=len(rows[0]);AA=[[fmpq(0)]*(2*nc)for _ in range(2*nr)]
 for i,row in enumerate(rows):
  for j,(a,b)in enumerate(row):AA[i][j]=a;AA[i][j+nc]=-b;AA[i+nr][j]=b;AA[i+nr][j+nc]=a
 rr=fmpq_mat(AA).rank();assert rr%2==0;return rr//2
assert qrank([[W[16*i+j]for j in range(16)]for i in range(16)])==6
reports=[]
for deg in [3,4]:
 words=list(itertools.product(range(4),repeat=deg));index={w:i for i,w in enumerate(words)};sources=[]
 for cut in range(deg-1):
  for left in itertools.product(range(4),repeat=cut):
   for right in itertools.product(range(4),repeat=deg-cut-2):
    for rel in rels:
     v=[(fmpq(0),fmpq(0))]*len(words)
     for i,j in itertools.product(range(4),repeat=2):v[index[left+(i,j)+right]]=rel[4*i+j]
     sources.append(v)
 rows=list(map(list,zip(*sources)));rank=qrank(rows);out={'degree':deg,'relation_rank_over_QQ_i':rank,'algebra_dimension':4**deg-rank};reports.append(out);print(out,time.monotonic()-begin,flush=True)
Path('work/4318_B_finite_ninth_exact_growth.json').write_text(json.dumps({'status':'EXACT_CUBIC_DESCENT_AND_QQ_I_GROWTH','branch':'B n³=-1/3, f=+3n/14','constant_tensor':[[str(a),str(b)]for a,b in W],'selected_relation_columns':cols,'degrees':reports,'seconds':time.monotonic()-begin},indent=2)+'\n')
