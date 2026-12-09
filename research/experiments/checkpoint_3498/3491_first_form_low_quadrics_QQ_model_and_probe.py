from pathlib import Path
import json,gzip,math,time,sys,functools,itertools
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
st=time.monotonic();degree=int(sys.argv[1])if len(sys.argv)>1 else 2;p=576460752303424801;q=576460752303425221;mod=p*q;iv=pow(p,-1,q);bound=math.isqrt(mod//2)
def reconstruct(c):
 r0,r1=mod,c;t0,t1=0,1
 while r1>bound:k=r0//r1;r0,r1=r1,r0-k*r1;t0,t1=t1,t0-k*t1
 if t1<0:r1,t1=-r1,-t1
 assert t1 and abs(t1)<=bound and math.gcd(r1,t1)==1
 return fmpq(r1,t1)
A=json.loads(gzip.decompress(Path('work/3488_global_low_quadrics_'+str(p)+'_d'+str(degree)+'.json.gz').read_bytes()));B=json.loads(gzip.decompress(Path('work/3488_global_low_quadrics_'+str(q)+'_d'+str(degree)+'.json.gz').read_bytes()));assert A['nullity']==B['nullity'];R=[[reconstruct(a+p*((b-a)*iv%q))for a,b in zip(ar,br)]for ar,br in zip(A['rref_rows'],B['rref_rows'])];out={'status':'QQ_LOW_DEGREE_QUADRICS_CANDIDATE_NOT_ORIGINAL_PROOF','parameter_degree':degree,'parameter_monomials':A['parameter_monomials'],'coordinate_monomials':A['coordinate_monomials'],'rows':[list(map(str,row))for row in R],'source_primes':[p,q]};Path('work/3491_global_QQ_low_quadrics_d'+str(degree)+'.json.gz').write_bytes(gzip.compress(json.dumps(out).encode()));nz=[v for row in R for v in row if v];print('QQ_QUADRICS','rows',len(R),'nonzero',len(nz),'max_num_bits',max(abs(int(c.numerator)).bit_length()for c in nz),'max_den_bits',max(int(c.denominator).bit_length()for c in nz),'seconds',time.monotonic()-st,flush=True)
ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(j)for j in range(11)]+['x','y','t']),ordering='lex');v=list(ctx.gens()[:11])+[ctx.constant(1)];x,y,t=ctx.gens()[-3:];pm=[x**a*y**b*t**c for a,b,c in A['parameter_monomials']];zero=ctx.constant(0);eq=[]
for row in R:
 Q=zero
 for k,(i,j)in enumerate(A['coordinate_monomials']):Q+=sum((row[k*len(pm)+r]*pm[r]for r in range(len(pm))),zero)*v[i]*v[j]
 eq.append(Q)
K=json.loads(gzip.decompress(Path('work/3474_first_form_global_canonical_kernel.json.gz').read_bytes()));C=[[zero for j in range(12)]for i in range(12)]
for row,(i,j)in enumerate(PAIRS):C[i][j]=sum((fmpq_mpoly(c,ctx)*v[k]for k,c in enumerate(K['kernel_numerator'][row])),zero);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
P=[pf(tuple(range(6))+tail)for tail in itertools.combinations(range(6,12),2)];lines=['ring r=(0,x,y,t),('+','.join('v'+str(j)for j in range(11))+'),dp;','option(redSB);','ideal I='+','.join(map(str,eq))+';','if(size(I)!='+str(len(eq))+'){print("ERROR_INPUT_SIZE");quit;}','int t0=timer;','ideal G=std(I);','print("QQ_LOW_QUAD_GB_SIZE="+string(size(G)));','print("QQ_LOW_QUAD_GB_VDIM="+string(vdim(G)));','print("QQ_LOW_QUAD_GB_TIME="+string(timer-t0));','write("work/3491_QQ_GB_d'+str(degree)+'.txt",G);','ideal P='+','.join(map(str,P))+';','if(size(P)!=15){print("ERROR_PF_SIZE");quit;}','int bad=0;int j;poly remp;for(j=1;j<=15;j++){remp=reduce(P[j],G);if(remp!=0){bad++;print("NONZERO_QQ_PF="+string(j));}}','print("QQ_ORIGINAL_BORDER_BAD="+string(bad));','print("QQ_LOW_QUAD_PROBE_COMPLETE");','quit;'];Path('work/3491_QQ_low_quad_probe_d'+str(degree)+'.sing').write_text('\n'.join(lines)+'\n');print('QQ_PROBE_PREPARED',time.monotonic()-st,flush=True)
