"""Discover and independently check QQ ideal identities for the entire lambda2 cover."""
import sys,json,gzip,itertools,time,re,argparse
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import fmpq,fmpq_mpoly_ctx
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
lam=1;tag='2582_form_II_x_one_empty_lift';start=time.monotonic();d=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(r for r in d['charts']if r['chart']=='v_one');x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:0,u:1,w:0})for c in row]for row in rec['polynomial_kernel']]);native=native_pfaffians(N,(x,),());ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('h',),ordering='lex');vv=s.symbols('v:12');h=s.Symbol('h');variables=vv+(h,)
def convert(expr):return ctx.from_dict({mon:fmpq(int(co.p),int(co.q))for mon,co in s.Poly(s.sympify(expr),*variables,domain=s.QQ).terms()})
P=ctx.from_dict(native['SS'].to_dict());border=[ctx.from_dict(native['pfaffian'](tuple(range(6))+(i,j)).to_dict())for i,j in itertools.combinations(range(6,12),2)];necessary={'relations':json.loads(Path('work/2579_form_II_x_one_GF_discovery.json').read_text())['records'][0]['rational_proposals']};quads=[convert(text)for text in necessary['relations']];sources=border+quads+[ctx.gens()[-1]*P-1]
normaltext=['1'];normal=list(map(convert,normaltext));fix=lambda z:re.sub(r'(\w+)\^(\d+)',r'(\1^(\2))',str(z).replace('**','^'))
script='ring r=0,('+','.join(map(str,variables))+'),dp;\nshort=0;\nideal ORIGINAL='+','.join(fix(q)for q in sources)+';\nideal NORMAL='+','.join(fix(q)for q in normal)+';\nmatrix LIFT=lift(ORIGINAL,NORMAL);\nmatrix CHECK=matrix(ORIGINAL)*LIFT-matrix(NORMAL);\nfor(int j=1;j<=ncols(CHECK);j++){if(CHECK[1,j]!=0){ERROR("OriginalLift");}}\nprint("QQ_IDEAL_LIFT_BEGIN");\nfor(int i=1;i<=nrows(LIFT);i++){for(int j=1;j<=ncols(LIFT);j++){if(LIFT[i,j]!=0){print("LIFT_ENTRY "+string(i)+","+string(j)+":"+string(LIFT[i,j]));}}}\nprint("QQ_IDEAL_LIFT_END");\nprint("FORM_III_LAMBDA2_EXACT_IDEAL_COVER_LIFT_PASS");quit;\n';Path('work/'+tag+'.sing').write_text(script);result=replay(script,tag,'scalar_quarter_Kronecker_samples_discovery','FORM_III_LAMBDA2_EXACT_IDEAL_COVER_LIFT_PASS',timeout=180,return_stdout=True);output=result.pop('stdout');Path('work/'+tag+'_raw.txt').write_text(output);identities=[[]for _ in normal]
for line in output.splitlines():
 if not line.startswith('LIFT_ENTRY '):continue
 ij,text=line[len('LIFT_ENTRY '):].split(':',1);i,j=map(int,ij.split(','));co=convert(text.replace('^','**'));identities[j-1].append({'source':i-1,'coefficient_polynomial':text.replace('^','**')})
for target,terms in zip(normal,identities):
 answer=sum((sources[term['source']]*convert(term['coefficient_polynomial'])for term in terms),ctx.constant(0));assert answer==target
report={'status':'PASS_CONDITIONAL_QQ_IDEAL_ONE_IDENTITY','scope':'ONE is an exact QQpolynomial combination of original15Pf, UNPROVED proposedquadrics andhP−1. Identify usedquadindices tocertifyactualnecessities next; no emptinessclaimyet.','lambda':lam,'proposed_quadrics':necessary['relations'],'used_quad_indices':sorted({term['source']-15 for row in identities for term in row if 15<=term['source']<15+len(quads)}),'source_count':len(sources),'normal_conditions':normaltext,'identities':identities,'replay':result,'seconds':time.monotonic()-start};Path('work/'+tag+'.json.gz').write_bytes(gzip.compress(json.dumps(report,separators=(',',':')).encode(),9,mtime=0));print('PASS_LAMBDA2_FULL_QQ_COVER_IDEAL_IDENTITIES',len(normal),sum(map(len,identities)),'SECONDS',time.monotonic()-start,flush=True)
