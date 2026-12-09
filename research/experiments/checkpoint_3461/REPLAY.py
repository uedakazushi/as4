"""Fresh first-form QQ identities and twelve actual rank-six constructions.

This does not assert AS regularity of the new fixed-x=1 candidates.
"""
from pathlib import Path
import sys,json,gzip,hashlib,math,time,functools,itertools
import sympy as s
from flint import fmpq,fmpq_poly,fmpq_mpoly
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[2];sys.path.insert(0,str(ROOT/'code'))
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_fixed_projection_kernel import PAIRS,Y
st=time.monotonic();manifest=json.loads((HERE/'manifest.json').read_text());dep=ROOT/manifest['uniform_dependency'];assert hashlib.sha256(dep.read_bytes()).hexdigest()==manifest['uniform_dependency_sha256'];rec=next(r for r in json.loads(dep.read_text())['charts']if r['chart']=='v_zero');x,y=s.symbols('x y',real=True);N=s.Matrix([[s.sympify(c,locals={'x':x,'y':y}).subs({x:1,y:0})for c in row]for row in rec['polynomial_kernel']]);a,b,c,d=Y;fresh=reconstruct_unit_kernel([a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c+a*a],(),());assert fresh['uniform_constraint_rank']==54 and fresh['kernel']*N[fresh['free_rows'],:]==N;nn=native_pfaffians(N,(),());ctx=nn['context'];g=ctx.gens();pf=[p for ix,p in nn['sources']];P=nn['SS'];D=math.lcm(*(int(c.denominator)for p in pf for c in p.to_dict().values()));intpf=[p*D for p in pf];w=json.loads(gzip.decompress((HERE/'quadric_witnesses.json.gz').read_bytes()));assert w['status']=='PASS_ALL66_ORIGINAL_FORMI_X1_QUADRATIC_QQ_IDENTITIES';count=0
for block in w['blocks']:
 for text,row in zip(block['quadrics'],block['weights']):
  weights=[(int(k),fmpq(c))for k,c in row.items()];LCD=math.lcm(*(int(c.denominator)for k,c in weights));answer=sum((intpf[k//12]*g[k%12]*int(co*LCD)for k,co in weights),ctx.constant(0));assert answer==P*fmpq_mpoly(text.replace('**','^'),ctx)*D*LCD;count+=1
print('PASS_ALL66_FRESH_ORIGINAL_QQ_QUADRIC_IDENTITIES',count,time.monotonic()-st,flush=True);assert count==66
rur=json.loads((HERE/'RUR.json').read_text());f=fmpq_poly([fmpq(c)for c in rur['minimal_polynomial']]);assert f.degree()==12 and f.gcd(f.derivative()).degree()==0;z=s.Symbol('v10');values=[]
for text in rur['compact_coordinates_in_primitive_variable']:
 q=s.Poly(s.sympify(text),z,domain=s.QQ);values.append(fmpq_poly([fmpq(str(q.nth(i)))for i in range(q.degree()+1)])%f)
C=[[fmpq_poly([])for j in range(12)]for i in range(12)]
for row,(i,j)in enumerate(PAIRS):co=sum((values[k]*fmpq(str(N[row,k]))for k in range(12)),fmpq_poly([]))%f;C[i][j]=co;C[j][i]=-co
@functools.lru_cache(None)
def actual_pf(ix):
 if not ix:return fmpq_poly([1])
 return sum((C[ix[0]][ix[j]]*actual_pf(ix[1:j]+ix[j+1:])*(-1 if j%2==0 else 1)for j in range(1,len(ix))),fmpq_poly([]))%f
assert all(not actual_pf(ix)for ix in itertools.combinations(range(12),8));assert actual_pf(tuple(range(6))).gcd(f).degree()==0;report={'status':'PASS_FRESH_QQ_66_NECESSITIES_AND12_ACTUAL_FIRST_FORM_CANDIDATES_NOT_AS','original_cyclic_rank':54,'original_Pfaffians_rebuilt':495,'QQ_P_colon_identities':66,'separable_RUR_degree':12,'all_actual495_Pf_zero_and_P_unit':True,'AS_regularity_proved':False,'CAS_free_replay':True,'seconds':time.monotonic()-st};(HERE/'certificate.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],time.monotonic()-st,flush=True)
