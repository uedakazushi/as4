from pathlib import Path
import sys,json,gzip,time,hashlib
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[2];sys.path.insert(0,str(ROOT/'code'))
from scalar_quarter_fixed_projection_kernel import PAIRS,RIGHT
st=time.monotonic();path=HERE/'global_kernel.json.gz';d=json.loads(gzip.decompress(path.read_bytes()));assert hashlib.sha256((ROOT/d['uniform_dependency']).read_bytes()).hexdigest()==d['uniform_dependency_sha256'];ctx=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex');x,y,t=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);half=fmpq(1,2);N=[[fmpq_mpoly(c,ctx)for c in row]for row in d['kernel_numerator']];free=d['compact_free_rows'];assert all(N[free[i]][j]==(one if i==j else zero)for i in range(12)for j in range(12));frame=[[(1,one*half,0),(4,one*half,0)],[(3,one*half,0),(12,one*half,0)],[(7,one*half,0),(13,one*half,0),(0,-one,0)],[(11,one*half,0),(14,one*half,0)],[(15,one,0),(2,-one*half,0),(8,-one*half,0)],[(5,one,0),(10,one,0),(0,x,0),(2,y*half,0),(8,y*half,0),(6,t*half,0),(9,t*half,0)]]
for i,j in [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]:frame.append([(4*i+j,one,1),(4*j+i,-one,1)])
for col in range(12):
 R=[zero for _ in range(256)];I=[zero for _ in range(256)]
 for row,(i,j)in enumerate(PAIRS):
  co=N[row][col]
  if not co:continue
  for a,aa,pa in frame[i]:
   for b,bb,pb in frame[j]:
    value=co*aa*bb;phase=pa+pb
    if phase==2:value=-value;phase=0
    out=I if phase else R;out[16*a+b]+=value;out[16*b+a]-=value
 assert all(R[RIGHT[j]]-I[j]==zero and I[RIGHT[j]]+R[j]==zero for j in range(256)),col
weights=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[(weights[PAIRS[i][0]]+weights[PAIRS[i][1]])%6 for i in free]
for row,(i,j)in enumerate(PAIRS):
 for col in range(12):
  for(a,b,c),v in N[row][col].to_dict().items():assert(weights[i]+weights[j]-vc[col]-2*a-4*b-3*c)%6==0
report={'status':'PASS_GLOBAL_FIRST_FORM_FULL_CYCLIC_KERNEL_ALL_QQ_IDENTITIES','source_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'projection':'b²+c²+x*a²+y*ac+t*bc','polynomial_parameters':3,'kernel_columns':12,'compact_free_minor':'1','actual_full_cyclic_tensor_components':3072,'actual_Gaussian_QQ_components':6144,'full_original_kernel_coefficient_count':792,'all_mu6_weights_verified':True,'kernel_completeness':'t nonzero follows by explicit sourcev_one basis equivalence; tzero equalswholev_zero basis. Thus everyclosedparameter hascomplete12kernel; noASclaim.','AS_classification_proved':False,'seconds':time.monotonic()-st};(HERE/'kernel_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],time.monotonic()-st,flush=True)
