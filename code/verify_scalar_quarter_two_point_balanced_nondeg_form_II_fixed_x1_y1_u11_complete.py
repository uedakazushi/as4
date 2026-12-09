"""Pure QQ original candidate completeness at x=y=1, on P*u11 nonzero.

Nine ORIGINAL Pfaffian membership identities, exact remaining QQ ideal,
and all12 alignments with the proved AS surface. No guessed GF equations.
"""
import gzip,hashlib,itertools,json,sys,time
from pathlib import Path
from functools import lru_cache
import sympy as s
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
sys.path.insert(0,str(Path(__file__).resolve().parent))
from scalar_quarter_fixed_projection_kernel import PAIRS
from scalar_quarter_native_pfaffians import native_pfaffians
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_fixed_x1_y1_u11_complete'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['uniform_kernel_dependency','proved_family_input','proved_AS_dependency','witness_stream']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
assert json.loads((ROOT/literal['proved_AS_dependency']).read_text())['status']=='PASS_ALL_CANDIDATE_CLOSED_SIMULTANEOUS_SURFACE_KOSZUL_AS4'
x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];ch=next(c for c in json.loads((ROOT/literal['uniform_kernel_dependency']).read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(co,locals={str(p):p for p in params}).subs({x:1,y:1,u:1,w:0})for co in row]for row in ch['polynomial_kernel']]);assert N.shape==(66,12)and not any(co.free_symbols for co in N)
nn=native_pfaffians(N,(s.Symbol('unused'),),());ctx=nn['context'];g=ctx.gens();P=nn['SS'];assert P
lin=[4*g[1]+5*g[10]+6*g[11],4*g[2]-g[10]+8*g[11],2*g[3]-g[10]+g[11],8*g[4]+g[10]-2*g[11],g[5]-g[10],2*g[6]-2*g[10]+5*g[11],4*g[7]-7*g[10]+10*g[11],4*g[8]-3*g[10]-2*g[11],2*g[9]-2*g[10]+3*g[11]]
assert len(lin)==len(literal['quadratic_targets'])==9
cache={};counts=[];seen=[]
with gzip.open(ROOT/literal['witness_stream'],'rt')as stream:
 for record in map(json.loads,stream):
  index=int(record['index']);assert index==len(seen)+1;seen.append(index);q=fmpq_mpoly(record['target'],ctx);assert q==g[11]*lin[index-1]and q==fmpq_mpoly(literal['quadratic_targets'][index-1],ctx)
  answer=ctx.constant(0);indices=set()
  for j,co in record['witness']:
   assert j not in indices;indices.add(j);co=fmpq(co);assert co
   if j not in cache:
    ix,k=literal['source_descriptors'][j];assert len(ix)==8 and len(set(ix))==8 and all(0<=h<12 for h in ix)and 0<=k<12;cache[j]=nn['pfaffian'](tuple(ix))*g[k]
   answer+=co*cache[j]
  assert answer==P*q;counts.append(len(indices));print('ORIGINAL_QQ_NECESSITY_IDENTITY_PASS',index,len(indices),flush=True)
assert seen==list(range(1,10))
z,t,h=s.symbols('z t h');values=[z,-5*t/4-s.Rational(3,2),t/4-2,t/2-s.Rational(1,2),s.Rational(1,4)-t/8,t,t-s.Rational(5,2),7*t/4-s.Rational(5,2),3*t/4+s.Rational(1,2),t-s.Rational(3,2),t,1];ctx=fmpq_mpoly_ctx.get(('z','t'),ordering='lex');C=[[ctx.constant(0)for j in range(12)]for i in range(12)]
for co,(i,j)in zip(N*s.Matrix(values),PAIRS):
 p=s.Poly(co,z,t,domain=s.QQ);cc=ctx.from_dict({mon:fmpq(str(co))for mon,co in p.terms()});C[i][j]=cc;C[j][i]=-cc
@lru_cache(None)
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),ctx.constant(0))
P=pf(tuple(range(6)));border=[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)]
def expr(p):return s.Poly.from_dict({mon:s.Rational(str(co))for mon,co in p.to_dict().items()},(z,t),domain=s.QQ).as_expr()
pp=expr(P);eq=[expr(p)for p in border if p]+[h*pp-1];print('TWO_COORDINATE_ORIGINAL_PF_READY',len(eq),time.monotonic()-start,flush=True);GG=s.groebner(eq,h,z,t,order='grevlex',domain=s.QQ);print('EXACT_ORIGINAL_REMAINING_IDEAL_PASS',time.monotonic()-start,flush=True)
model=[t*t-2*t+4,8*z+9*t+14,21*h-2*t+6];assert all(GG.reduce(p)[1]==0 for p in model);MG=s.groebner(model,h,z,t,order='grevlex',domain=s.QQ);assert all(MG.reduce(p)[1]==0 for p in eq);# The exact original ideal is (t²-2t+4,8z+9t+14,21h-2t+6).
f=s.Poly(t*t-2*t+4,t,domain=s.QQ);assert f.is_irreducible and f.discriminant()!=0;closed=[s.cancel(s.sympify(v).subs(z,-(9*t+14)/8))for v in values];PP=s.Poly(pp.subs(z,-(9*t+14)/8),t,domain=s.QQ).rem(f);assert PP.as_expr()==-s.Rational(3,2)*(t+1)and PP.gcd(f).degree()==0
# All twelve original compact coordinates equal the proved surface at x=1,r=t-1.
family=json.loads((ROOT/literal['proved_family_input']).read_text());rr=s.Symbol('r',real=True)
for j,(num,den)in enumerate(zip(family['numerators'],family['denominators'])):
 exprnum=s.sympify(num,locals={'x':x,'r':rr}).subs({x:1,rr:t-1});exprden=s.sympify(den,locals={'x':x,'r':rr}).subs({x:1,rr:t-1});aa=s.Poly(exprnum,t,domain=s.QQ);bb=s.Poly(exprden,t,domain=s.QQ);assert bb.gcd(f).degree()==0;reduced=(aa*s.invert(bb,f)).rem(f);assert reduced==s.Poly(closed[j],t,domain=s.QQ).rem(f)
assert s.Poly(((1-(t-1)**2)/4)-1,t,domain=s.QQ).rem(f).is_zero
rval=t-1;H1=(1+3*rval)*(1-rval*rval)-8;H2=(1+rval)*(1-rval)**2-8;delta=s.Poly(rval*(1-rval*rval)*H1*H2,t,domain=s.QQ).rem(f);assert delta.gcd(f).degree()==0
report={'status':'PASS_COMPLETE_ORIGINAL_FIXED_X1_Y1_U11_NONZERO_CANDIDATE_CHART','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_QQ_membership_identities':9,'nonzero_witness_coefficients':counts,'all_source_terms_are_original_8Pf_times_one_compact_variable':True,'normalization':'u11=1 by nonzero highest-tensor scalar; P remains nonzero','remaining_original_ideal_basis':[str(p.as_expr())for p in GG.polys],'parameter_polynomial':str(f.as_expr()),'original_P_on_candidates':str(PP.as_expr()),'all12_coordinates':[str(v)for v in closed],'proved_AS_family_alignment':'x=1,r=t-1,r²=-3; all12 compact coordinates and projection match; candidate divisor is coprime to t²-2t+4','closed_candidates':2,'full_isomorphisms':'Two distinct graded isomorphism classes for the fixed cyclic sign; x=y=1 forces zeta=1 in the full normalizer','Aut_gr':'Gm','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Only the P*u11-nonzero chart at x=y=1; the u11-zero chart and all-parameter candidate coverage remain open.','Global classification, independent audit and novelty research remain open.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS_COMPLETE_ORIGINAL_FIXED_CANDIDATE_CHART',time.monotonic()-start,flush=True)
