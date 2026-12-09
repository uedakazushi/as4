"""Replay full QQ Pfaffian identities for the original nonzero chart, no sampling."""
from pathlib import Path
import json,time,sys,hashlib,gzip,sympy as s
from flint import fmpq,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from scalar_quarter_fixed_projection_kernel import PAIRS
from scalar_quarter_native_pfaffians import native_pfaffians
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_nonzero_cubic_necessities'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['uniform_kernel_dependency','witness_stream']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
x,y,u,w,xi,eta=s.symbols('x y u w xi eta',real=True);params=[x,y,u,w];chart=next(c for c in json.loads((ROOT/literal['uniform_kernel_dependency']).read_text())['charts']if c['chart']=='v_one');original=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:xi/y,u:1,w:0})for c in row]for row in chart['polynomial_kernel']]);ell=literal['original_coordinate_weights_ell'];weights=literal['frame_weights'];N=s.zeros(66,12)
for row,(a,b)in enumerate(PAIRS):
 for j in range(12):
  co=s.expand(original[row,j]*y**(weights[a]+weights[b]-6+ell[j]));answer=0
  for term in s.Add.make_args(co):
   if not term:continue
   e=int(term.as_powers_dict().get(y,0));assert e%3==0;answer+=term/y**e*eta**(e//3)
  N[row,j]=s.cancel(answer);assert s.cancel(N[row,j].subs(eta,y**3)-co)==0
T=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in literal['compact_change']]);assert T.shape==(12,12)and s.cancel(T.det())==1;assert list(T[11,:])==[s.Integer(0)]*11+[s.Integer(1)]
for c in T:s.Poly(c,xi,domain=s.QQ)
N=(N*T).applyfunc(s.cancel);assert all(s.degree(s.cancel(c*eta),xi)<=1 for c in N if c)
n=native_pfaffians(N,(xi,eta),(eta,));assert n['unit_denominator_exponents']==[0,1];ctx=n['context'];g=ctx.gens();polys=[p for ix,p in n['sources']];normalizations=[]
for p in polys:
 z=ctx.from_dict({m:c for m,c in p.to_dict().items()if m[11]==0});assert z;ep=int(min(m[-1]for m in z.to_dict()));z=z//g[-1]**ep;normalizations.append((z.leading_coefficient(),ep))
K=max(ep for lc,ep in normalizations);basis=literal['source_parameter_multipliers'];assert basis==[[0,0],[1,0],[0,1],[2,0],[1,1],[0,2]];records=[]
with gzip.open(ROOT/literal['witness_stream'],'rt')as stream:
 for index,rec in enumerate(map(json.loads,stream)):
  assert rec['cleared_eta_exponent']==K;lift=ctx.constant(0);seen=set()
  for h,co in rec['relation_witness']:
   assert isinstance(h,int)and 0<=h<495*6 and h not in seen;seen.add(h);i,k=divmod(h,6);a,b=basis[k];lc,ep=normalizations[i];lift+=fmpq(co)/lc*g[-1]**(K-ep+b)*g[-2]**a*polys[i]
  sv=rec['u11_valuation'];ep=rec['removed_eta_power'];lc=fmpq(rec['removed_rational_leading_coefficient']);q=fmpq_mpoly(rec['divided_equation'],ctx);assert sv==1 and ep>=0 and lc and q;assert all(sum(m[:12])==3 for m in q.to_dict());assert lift==lc*g[11]**sv*g[-1]**ep*q
  records.append({'index':index+1,'witness_terms':len(seen),'u11_valuation':sv,'eta_power':ep,'equation_terms':len(q)});print('FULL_QQ_ORIGINAL_CUBIC_NECESSITY_PASS',index+1,len(seen),flush=True)
assert len(records)==literal['equation_count']==54
report={'status':'PASS_ALL_PARAMETER_ORIGINAL_NONZERO_CHART_CUBIC_NECESSITIES','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_kernel_descent_identities':792,'compact_change_determinant':1,'original_u11_preserved':True,'native_eta_clearing_exponents':[0,1],'necessary_equations':54,'equations_are_claimed_independent':False,'all_original_QQ_polynomial_identities':records,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Necessary equations only; neither their sufficiency nor original nonzero-chart candidate coverage is asserted.','P need not be inverted; only eta and the preserved u11 coordinate are required nonzero.','Global AS4 classification, independent audit and novelty research remain open.'],'seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'])
