"""Compose discovered QQ witnesses into direct original P²-in-Pf8 identities."""
import sys,json,gzip,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.rings import ring
from flint import fmpq
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();d=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(r for r in d['charts']if r['chart']=='v_one');x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];vv=s.symbols('v:12');h=s.Symbol('h');results=[]
for lam in [1,-1]:
 qq=json.loads(gzip.decompress(Path('work/2539_form_III_lambda_'+str(lam)+'_QQ_used_necessities.json.gz').read_bytes()));lift=json.loads(gzip.decompress(Path('work/2538_form_III_lambda_'+str(lam)+'_empty_lift.json.gz').read_bytes()));N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:lam,u:0,w:0})for c in row]for row in rec['polynomial_kernel']]);native=native_pfaffians(N,(x,),());ctx=native['context'];R,*_=ring(vv,s.QQ)
 def convert(expr):return ctx.from_dict({mon+(0,):fmpq(int(c.p),int(c.q))for mon,c in s.Poly(expr,*vv,domain=s.QQ).terms()})
 Ls={};saturation=15+len(lift['proposed_quadrics'])
 for term in lift['identities'][0]:
  j=term['source'];expr=s.sympify(term['coefficient_polynomial'])
  if j==saturation:assert expr==-1;continue
  assert 15<=j<saturation
  expr1=expr.subs(h,1);assert s.expand(expr-h*expr1)==0;Ls[j-15]=convert(expr1)
 assert sorted(Ls)==qq['used_quad_indices']
 quads=[convert(s.sympify(lift['proposed_quadrics'][j]))for j in qq['used_quad_indices']];assert sum((Ls[j]*quad for j,quad in zip(qq['used_quad_indices'],quads)),ctx.constant(0))==native['SS']
 raw={};origins={}
 for ix,pp in native['sources']:
  if not pp:continue
  p=R.from_dict({tuple(map(int,m[:12])):s.QQ.convert(c)for m,c in pp.to_dict().items()})
  for j,v in enumerate(R.gens):
   poly=p*v;cc=sorted(poly.items())[0][1];poly=poly/cc;key=tuple((m,str(c))for m,c in sorted(poly.items()));raw[key]=poly;origins[key]=(ix,j,fmpq(int(cc.numerator),int(cc.denominator)))
 origin=list(origins.values());assert len(origin)==qq['witness']['source_count'];co_sources={}
 for qindex,terms in zip(qq['used_quad_indices'],qq['witness']['identities']):
  L=Ls[qindex]
  for term in terms:
   idx=term['source'];co_sources[idx]=co_sources.get(idx,ctx.constant(0))+L*fmpq(term['coefficient'])
 grouped={}
 for idx,co in co_sources.items():
  if not co:continue
  ix,j,cc=origin[idx];grouped[ix]=grouped.get(ix,ctx.constant(0))+co*ctx.gens()[j]/cc
 grouped={ix:co for ix,co in grouped.items()if co};assert sum((native['pfaffian'](ix)*co for ix,co in grouped.items()),ctx.constant(0))==native['SS']**2
 entries=[];bits=0
 for ix,co in sorted(grouped.items()):
  coeff=[]
  for m,c in sorted(co.to_dict().items()):
   assert m[-1]==0 and sum(m)==2;coeff.append([list(map(int,m[:-1])),str(c)]);bits=max(bits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length())
  entries.append({'pfaffian_indices':list(ix),'coefficient_quadratic':coeff})
 results.append({'lambda':lam,'status':'PASS_DIRECT_ORIGINAL_P_SQUARED_IDENTITY','identity':'P²=sum quadratic(v)*originalPf8','coefficients':entries,'max_coefficient_bits':bits,'nonzero_original_Pfaffians_used':len(entries),'quadratic_coefficient_monomials':sum(len(e['coefficient_quadratic'])for e in entries)});print('PASS_DIRECT_ORIGINAL_P_SQUARED_IDENTITY',lam,'PFAFFIANS',len(entries),'MONOMIALS',results[-1]['quadratic_coefficient_monomials'],'BITS',bits,'SECONDS',time.monotonic()-start,flush=True)
report={'status':'PASS_BOTH_ORIGINAL_P_SQUARED_IDENTITIES','scope':'Direct originalQQPf8idealidentitiesP² forlambda±1; entailsnoPunitrank6candidate andhencenoAS','cases':results,'seconds':time.monotonic()-start};Path('work/2541_pm_one_direct_P_squared_certificate.json.gz').write_bytes(gzip.compress(json.dumps(report,separators=(',',':')).encode(),9,mtime=0));print('PASS_DIRECT_PM1_P_SQUARED_CERTIFICATES',time.monotonic()-start,flush=True)
