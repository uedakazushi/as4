from pathlib import Path
import json,gzip,functools,time
from flint import nmod_mpoly,nmod_mpoly_ctx
import sys
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
p=int(sys.argv[1])if len(sys.argv)>1 else 1009
degree=int(sys.argv[2])if len(sys.argv)>2 else 1
D=json.loads(gzip.decompress(Path('work/3488_global_low_quadrics_'+str(p)+'_d'+str(degree)+'.json.gz').read_bytes()));ctx=nmod_mpoly_ctx.get(tuple(['v'+str(j)for j in range(11)]+['x','y','t']),p,ordering='lex');v=list(ctx.gens()[:11])+[ctx.constant(1)];x,y,t=ctx.gens()[-3:];pm=[x**a*y**b*t**c for a,b,c in D['parameter_monomials']];zero=ctx.constant(0);eq=[]
for row in D['rref_rows']:
 q=zero
 for k,(i,j)in enumerate(D['coordinate_monomials']):
  co=sum((int(row[k*len(pm)+r])*pm[r]for r in range(len(pm))),zero);q+=co*v[i]*v[j]
 eq.append(q)
K=json.loads(gzip.decompress(Path('work/3474_first_form_global_canonical_kernel.json.gz').read_bytes()));C=[[zero for j in range(12)]for i in range(12)]
for row,(i,j)in enumerate(PAIRS):C[i][j]=sum((nmod_mpoly(c,ctx)*v[k]for k,c in enumerate(K['kernel_numerator'][row])),zero);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
import itertools
P=[pf(tuple(range(6))+tail)for tail in itertools.combinations(range(6,12),2)]
lines=['ring r=('+str(p)+',x,y,t),('+','.join('v'+str(j)for j in range(11))+'),dp;','option(redSB);','ideal I='+','.join(map(str,eq))+';','int t0=timer;','ideal G=std(I);','print("LOW_QUAD_GB_SIZE="+string(size(G)));','print("LOW_QUAD_GB_VDIM="+string(vdim(G)));','print("LOW_QUAD_GB_TIME="+string(timer-t0));','write("work/3489_GB_'+str(p)+'.txt",G);','ideal P='+','.join(map(str,P))+';','int bad=0;int j;poly q;for(j=1;j<=size(P);j++){q=reduce(P[j],G);if(q!=0){bad++;print("NONZERO_PF="+string(j));}}','print("ORIGINAL_BORDER_BAD="+string(bad));','quit;'];Path('work/3489_low_quad_probe_'+str(p)+'_d'+str(degree)+'.sing').write_text('\n'.join(lines)+'\n');print('PREPARED',len(eq),'Pfmaxterms',max(map(len,P)),flush=True)
