"""Exact QQ original-Pfaffian witness for a sufficient subset of IV necessities."""
import sys,json,itertools,time,gzip,argparse
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_native_pfaffians import native_pfaffians
from flint import nmod_mat,fmpq,fmpq_mat
from exact_polynomial_span import polynomial_hash,verify_polynomial_span
parser=argparse.ArgumentParser();parser.add_argument('--character',type=int,choices=[0,1,2],required=True);args=parser.parse_args();character=args.character;gf=json.loads(Path('work/2563_form_II_binary_base_GF_discovery.json').read_text());vc=gf['coordinate_characters_mod3'];fw=[2,1,0,0,2,1,2,2,1,1,0,0];tag='2567_form_II_character_'+str(character)+'_QQ';start=time.monotonic();d=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());r=next(r for r in d['charts']if r['chart']=='v_one');x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:0,y:0,u:1,w:0})for c in row]for row in r['polynomial_kernel']]);native=native_pfaffians(N,(x,),());R,*_=ring(s.symbols('v:12'),s.QQ)
def conv(pp):return R.from_dict({tuple(map(int,m[:12])):s.QQ.convert(c)for m,c in pp.to_dict().items()})
P=conv(native['SS']);raw={}
for ix,pp in native['sources']:
 if not pp:continue
 q=conv(pp)
 for j,vv in enumerate(R.gens):
  if(sum(fw[k]for k in ix)+vc[j])%3!=character:continue
  qq=q*vv;items=sorted(qq.items());cc=items[0][1];qq=qq/cc;key=tuple((m,str(c))for m,c in sorted(qq.items()));raw[key]=qq
sources=list(raw.values());v=R.gens;relations=[R.from_expr(s.sympify(text))for text in gf['records'][character]['rational_proposals']];targets=[P*q for q in relations];mons=sorted({m for pp in sources+targets for m in pp});mi={m:j for j,m in enumerate(mons)};prime=1009

def rows(polys,columns=None,modular=False):
 lookup=mi if columns is None else{mons[j]:k for k,j in enumerate(columns)};out=[]
 for pp in polys:
  rr=[0]*len(lookup)
  for mon,c in pp.items():
   if mon in lookup:rr[lookup[mon]]=int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)%prime if modular else fmpq(int(c.numerator),int(c.denominator))
  out.append(rr)
 return out
E,rank=nmod_mat(rows(sources,modular=True),prime).rref();cc=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];del E
order=sorted(range(len(sources)),key=lambda j:len(sources[j]));ET,rank2=nmod_mat(rows([sources[j]for j in order],cc,True),prime).transpose().rref();assert rank2==rank;rr=[order[next(j for j in range(ET.ncols())if ET[k,j])]for k in range(rank)];del ET
print('FORM_II_CHARACTER_QQ_WITNESS_SELECTED',rank,'TARGETS',len(targets),'SECONDS',time.monotonic()-start,flush=True)
BB=fmpq_mat(rows([sources[j]for j in rr],cc)).transpose();TT=fmpq_mat(rows(targets,cc)).transpose();solution=BB.solve(TT,algorithm='dixon');assert BB*solution==TT;print('FORM_II_CHARACTER_QQ_WITNESS_SOLVED','SECONDS',time.monotonic()-start,flush=True)
# Verify ALL monomial coefficients with native flint, not just the selected minor.
ctx=native['context'];nsources=[ctx.from_dict({m+(0,):fmpq(int(c.numerator),int(c.denominator))for m,c in pp.items()})for pp in sources];identities=[]
for j,target in enumerate(targets):
 answer=ctx.constant(0);terms=[]
 for k,src in enumerate(rr):
  co=solution[k,j]
  if co:answer+=co*nsources[src];terms.append({'source':src,'coefficient':str(co)})
 expected=ctx.from_dict({m+(0,):fmpq(int(c.numerator),int(c.denominator))for m,c in target.items()});assert answer==expected;identities.append(terms);print('FORM_II_CHARACTER_ORIGINAL_ALL_QQ_COEFFICIENTS_PASS',j,'SECONDS',time.monotonic()-start,flush=True)
used={r['source']for terms in identities for r in terms};witness={'status':'PASS','source_count':len(sources),'target_hashes':[polynomial_hash(p)for p in targets],'source_hashes':{str(j):polynomial_hash(sources[j])for j in used},'identities':identities,'discovery_primes':[prime],'modular_rank_not_an_assumption':True,'exact_solver':'FLINT fmpq_mat.solve Dixon + native complete QQ polynomial identity verification'}
report={'status':'PASS_EXACT_QQ_NECESSITIES','scope':'Full character-block P*quadratic necessities as actual QQlinear combinations of originalPf8 timeslinear. NoASclaim yet.','character':character,'relations':list(map(str,relations)),'witness':witness,'seconds':time.monotonic()-start};Path('work/'+tag+'.json.gz').write_bytes(gzip.compress(json.dumps(report,separators=(',',':')).encode(),9,mtime=0));print('PASS_FORM_II_CHARACTER_FULL_ORIGINAL_QQ_NECESSITIES',time.monotonic()-start,flush=True)
