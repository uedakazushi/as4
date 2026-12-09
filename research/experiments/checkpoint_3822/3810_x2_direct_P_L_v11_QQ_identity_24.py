from pathlib import Path
import time,json,sys,itertools,functools,sympy as S
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,ctx as flint_context
from sympy.polys.rings import ring
sys.path.insert(0,'code')
from exact_polynomial_span_blocks import certify_polynomial_span_blocks
st=time.monotonic();flint_context.threads=3;D=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'));qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12)));v=qc.gens();Z=qc.constant(0)
def ev(text):
 out=S.Rational(0)
 for m,c in fmpq_mpoly(text,pc).to_dict().items():
  if not m[1]and not m[2]:out+=S.Rational(str(c))*2**int(m[0])
 return out
C=[[Z]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 co=sum((qc.constant(fmpq(str(ev(c))))*v[k]for k,c in enumerate(row)if c!='0'),Z);C[i][j]=co;C[j][i]=-co
@functools.lru_cache(None)
def pf(ix):
 if not ix:return qc.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),Z)
R,*vv=ring(tuple('v'+str(j)for j in range(12)),S.QQ)
def convert(p):return R.from_dict({m:S.QQ.convert(S.Rational(str(c)))for m,c in p.to_dict().items()})
pfs=[convert(pf(ix))for ix in itertools.combinations(range(12),8)];P=convert(pf(tuple(range(6))));Ls=[sum((S.QQ.convert(ev(c))*vv[k]for k,c in enumerate(row)),R.zero)for row in D['linear_rows']];sources=[q*vj for q in pfs for vj in vv];targets=[P*L*vv[11]for L in Ls];print('FIXED_X2_EXACT_DEGREE5_SOURCES',len(sources),time.monotonic()-st,flush=True)
report=certify_polynomial_span_blocks(sources,targets,max_primes=24);report['scope']='Three exactQQ identities P*Lj*v11 in ORIGINAL495Pf*V at fixedx2,y=t0. No boundary or fullgenericnecessity by itself.';report['seconds']=time.monotonic()-st;Path('work/3810_x2_direct_QQ_span_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS_X2_ALLTHREE_P_L_V11_EXACT_QQ_IDENTITIES',report['seconds'],flush=True)
