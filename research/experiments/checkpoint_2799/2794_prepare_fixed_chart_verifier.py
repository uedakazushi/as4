from pathlib import Path
import json,hashlib,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_II_fixed_x1_y1_u11_complete';meta=json.loads(Path('work/2791_nine_linear_QQ_metadata.json').read_text());assert meta['status']=='PASS_NINE_ORIGINAL_QQ_U11_LINEAR_IDENTITIES_AT_FIXED_X1_Y1_ONLY';stream='research_inputs/'+slug+'_witnesses.jsonl.gz';shutil.copy2('work/2791_nine_linear_QQ_witnesses.jsonl.gz',stream);kernel='certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json';family='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_surface_generic_AS.json';proved='certificates/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_surface_uniform_AS_certificate.json';data={'uniform_kernel_dependency':kernel,'uniform_kernel_dependency_sha256':hashlib.sha256(Path(kernel).read_bytes()).hexdigest(),'proved_family_input':family,'proved_family_input_sha256':hashlib.sha256(Path(family).read_bytes()).hexdigest(),'proved_AS_dependency':proved,'proved_AS_dependency_sha256':hashlib.sha256(Path(proved).read_bytes()).hexdigest(),'witness_stream':stream,'witness_stream_sha256':hashlib.sha256(Path(stream).read_bytes()).hexdigest(),'source_descriptors':meta['source_descriptors'],'quadratic_targets':meta['quadratic_targets'],'scope':'Complete original rank6/cyclic candidate chart at x=y=1 with P*u11 nonzero, for a fixed cyclic sign. No u11-zero chart or all-parameter candidate completeness.'};Path('research_inputs/'+slug+'.json').write_text(json.dumps(data,indent=2)+'\n')
head='''"""Pure QQ original candidate completeness at x=y=1, on P*u11 nonzero.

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
SLUG='''+repr(slug)+'''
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
'''
small=Path('work/2792_remaining_two_coordinates.py').read_text();a=small.index('z,t,h=s.symbols');b=small.index("out={'status'");small=small[a:b];small=small.replace("print('STRICT_QQ_TWO_COORDINATE_GB',[str(p.as_expr())for p in GG.polys],time.monotonic()-start,flush=True)","print('EXACT_ORIGINAL_REMAINING_IDEAL_PASS',time.monotonic()-start,flush=True)")
end='''# The exact original ideal is (t²-2t+4,8z+9t+14,21h-2t+6).
f=s.Poly(t*t-2*t+4,t,domain=s.QQ);assert f.is_irreducible and f.discriminant()!=0;closed=[s.cancel(v.subs(z,-(9*t+14)/8))for v in values];PP=s.Poly(pp.subs(z,-(9*t+14)/8),t,domain=s.QQ).rem(f);assert PP.as_expr()==-s.Rational(3,2)*(t+1)and PP.gcd(f).degree()==0
# All twelve original compact coordinates equal the proved surface at x=1,r=t-1.
family=json.loads((ROOT/literal['proved_family_input']).read_text());rr=s.Symbol('r',real=True)
for j,(num,den)in enumerate(zip(family['numerators'],family['denominators'])):
 exprnum=s.sympify(num,locals={'x':x,'r':rr}).subs({x:1,rr:t-1});exprden=s.sympify(den,locals={'x':x,'r':rr}).subs({x:1,rr:t-1});aa=s.Poly(exprnum,t,domain=s.QQ);bb=s.Poly(exprden,t,domain=s.QQ);assert bb.gcd(f).degree()==0;reduced=(aa*s.invert(bb,f)).rem(f);assert reduced==s.Poly(closed[j],t,domain=s.QQ).rem(f)
assert s.Poly(((1-(t-1)**2)/4)-1,t,domain=s.QQ).rem(f).is_zero
rval=t-1;H1=(1+3*rval)*(1-rval*rval)-8;H2=(1+rval)*(1-rval)**2-8;delta=s.Poly(rval*(1-rval*rval)*H1*H2,t,domain=s.QQ).rem(f);assert delta.gcd(f).degree()==0
report={'status':'PASS_COMPLETE_ORIGINAL_FIXED_X1_Y1_U11_NONZERO_CANDIDATE_CHART','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_QQ_membership_identities':9,'nonzero_witness_coefficients':counts,'all_source_terms_are_original_8Pf_times_one_compact_variable':True,'normalization':'u11=1 by nonzero highest-tensor scalar; P remains nonzero','remaining_original_ideal_basis':[str(p.as_expr())for p in GG.polys],'parameter_polynomial':str(f.as_expr()),'original_P_on_candidates':str(PP.as_expr()),'all12_coordinates':[str(v)for v in closed],'proved_AS_family_alignment':'x=1,r=t-1,r²=-3; all12 compact coordinates and projection match; candidate divisor is coprime to t²-2t+4','closed_candidates':2,'full_isomorphisms':'Two distinct graded isomorphism classes for the fixed cyclic sign; x=y=1 forces zeta=1 in the full normalizer','Aut_gr':'Gm','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Only the P*u11-nonzero chart at x=y=1; the u11-zero chart and all-parameter candidate coverage remain open.','Global classification, independent audit and novelty research remain open.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print('PASS_COMPLETE_ORIGINAL_FIXED_CANDIDATE_CHART',time.monotonic()-start,flush=True)
'''
Path('code/verify_'+slug+'.py').write_text(head+small+end)
