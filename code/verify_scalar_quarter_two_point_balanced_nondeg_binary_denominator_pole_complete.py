"""Exact finite Koszul flags on both A0 normalization charts."""
import sys,json,gzip,runpy,time,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
ROOT=Path(__file__).resolve().parents[1]
start=time.monotonic();ns=runpy.run_path(str(ROOT/'code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py'),init_globals={'AS4_WRITE_CERTIFICATE':False});literal_path=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_denominator_pole_data.json.gz';literal=json.loads(gzip.decompress(literal_path.read_bytes()))
from scalar_quarter_binary_A0_exact_necessities import verify_B,verify_AD,verify_cover
necessary_report={'B':verify_B(ROOT,literal),'AD':verify_AD(ROOT,literal),'cover':verify_cover(ns,ROOT,literal)}
pd=json.loads(gzip.decompress((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz').read_bytes()));limits=literal['limits'];K=s.QQ.algebraic_field(s.I,s.sqrt(13),s.sqrt(37));ii=K.from_sympy(s.I);tt=K.from_sympy((s.sqrt(37)+s.sqrt(13))/2);k4theta=K.from_sympy(s.sqrt(13)+s.sqrt(37));PREC=40
assert s.expand(K.ext.as_expr()-(s.I+s.sqrt(13)+s.sqrt(37)))==0
class Adapter:
 zero=K.zero;one=K.one
 def __call__(self,v):return v if isinstance(v,type(K.one))else K.convert(v)
def dk(co):return sum((K.convert(s.Rational(c))*k4theta**(len(co)-1-j)for j,c in enumerate(co)),K.zero)
results=[]
for record in limits['cases']:
 chart=record['chart'];S=dk(record['r_square']);R=NativeQuadraticFunctionField(Adapter(),S);rR=R.generator;T0=tt*tt;G=NativeQuadraticFunctionField(R,R(T0-4));deltaG=G.generator
 def liftR(co):return NativeQuadraticFraction(G,co,R.zero)
 rG=liftR(rR)
 def decode(co):return NativeQuadraticFraction(R,dk(co['a']),dk(co['b']))
 Fs={int(j):decode(c)for j,c in record['F'].items()};Gs={int(j):decode(c)for j,c in record['G'].items()};ff=decode(record['f']);Bv={int(j):decode(c)for j,c in record['B'].items()};assert ff.norm()
 def param(co,gaussian=False):return R(sum((K.from_sympy(c)*tt**int(m[0])for m,c in s.Poly(co,ns['t'],domain=s.QQ_I if gaussian else s.QQ).terms()),K.zero))
 N=[[param(c)for c in row]for row in ns['N']];KA=ns['CubicAlgebra'](R,ff);z=KA.generator;zinv=z**2*KA(R.one/ff);v=[KA.zero]*12
 for j,c in Bv.items():v[j]=KA(c)
 for j,c in Fs.items():v[j]=z*KA(c)
 for j,c in Gs.items():v[j]=zinv*KA(c)
 v[11]=z;CC=[[KA.zero]*12 for i in range(12)]
 for row,(i,j)in zip(N,ns['PAIRS']):CC[i][j]=sum((KA(c)*v for c,v in zip(row,v)),KA.zero);CC[j][i]=-CC[i][j]
 frame=[[(j,param(co,True))for j,co in enumerate(row)if co]for row in ns['frame'].tolist()];weights=[0,-1,2,1];wd=[]
 for row in range(16):
  for col in range(16):
   ww=sum((KA(a)*CC[i][j]*KA(b)for i,a in frame[row]for j,b in frame[col]),KA.zero);a,b=divmod(row,4);c,d=divmod(col,4);exponent=2-sum(weights[j]for j in [a,b,c,d]);ww=ww*(z**exponent if exponent>=0 else zinv**(-exponent));assert not ww.co[1]and not ww.co[2];wd.append(liftR(ww.co[0]))
 print('A0_EXACT_ORIGINAL_CUBIC_W_DESCENT_BUILT',chart,'SECONDS',time.monotonic()-start,flush=True)

 saved=next(c for c in literal['flags']['cases']if c['chart']==chart);kappa=K.from_sympy(K.ext.as_expr())
 def kc(co):return sum((K.convert(s.Rational(c))*kappa**(len(co)-1-j)for j,c in enumerate(co)),K.zero)
 def rc(co):return NativeQuadraticFraction(R,kc(co[0]),kc(co[1]))
 def gc(co):return NativeQuadraticFraction(G,rc(co[0]),rc(co[1]))
 lead=gc(saved['aux_leading']);assert lead.norm().norm();Q=NativeQuadraticFunctionField(G,lead)
 def qc(co):return NativeQuadraticFraction(Q,gc(co[0]),gc(co[1]))
 def liftQ(co):return NativeQuadraticFraction(Q,co,G.zero)
 points=[[qc(c)for c in row]for row in saved['points']];spaces={int(j):[[qc(c)for c in row]for row in rows]for j,rows in saved['spaces'].items()};table={int(j):tuple(v)for j,v in saved['table'].items()};wq=list(map(liftQ,wd));assert wd==list(map(gc,saved['wd']))
 assert points[:2]==[[Q.zero,Q.one,liftQ(liftR(ff)*(-G(tt)+deltaG)/2),Q.zero],[Q.zero,Q.one,liftQ(liftR(ff)*(-G(tt)-deltaG)/2),Q.zero]]
 prime,im,m13,m37,kk,rm,dm,tm=saved['embedding'];assert s.isprime(prime)and im*im%prime==prime-1 and m13*m13%prime==13 and m37*m37%prime==37
 def sampleK(co):
  out=0
  for a in co.to_list():out=(out*kk+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
  return out
 def sampleR(co):return(sampleK(co.a)+rm*sampleK(co.b))%prime
 def sampleG(co):return(sampleR(co.a)+dm*sampleR(co.b))%prime
 def sample(co):return(sampleG(co.a)+tm*sampleG(co.b))%prime
 assert rm*rm%prime==sampleK(S)and dm*dm%prime==sampleR(G.square)and tm*tm%prime==sampleG(lead)
 def unit(nn):assert nn.norm().norm()
 fil=certify(wq,Q,sample,prime,spaces,points,table,int(pd['full']),unit_callback=unit);norms=fil.pop('pivot_norms');assert len(norms)==197 and all(nn.norm().norm()for nn in norms)
 results.append({'chart':chart,'status':'PASS','normalization':'D=1'if chart=='D1'else'D=0,mu=1','verified_nonzero_pivot_norms':197,'filtration':fil,'original_GL_coefficients':256,'auxiliary_leading_Laurent_valuation':saved['aux_Laurent_valuation'],'embedding_for_pivots_only':saved['embedding']});print('PASS A0_EXACT_FINITE_KOSZUL_FLAG',chart,'SECONDS',time.monotonic()-start,flush=True)
import hashlib
SLUG='scalar_quarter_two_point_balanced_nondeg_binary_denominator_pole_complete'
necessary_path=ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_binary_necessity_certificate.json';necessary=json.loads(necessary_path.read_text());assert necessary['status']=='PASS'
necessary_input=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_necessity.json.gz';assert hashlib.sha256(necessary_input.read_bytes()).hexdigest()==necessary['input_sha256']
assert len(results)==2 and len(necessary_report['cover'])==2
report={'status':'PASS','scope':'ENTIRE closed A=T²−25T+36=0 binary projection fibers: exactly12 normalized rank6 P-unit scalar-cyclic tops per fixedt, ALL AS4/HS4, TWO full classes per Nakayama sign, full gradedAutGm. Six tops in D1, six in D0 normalizedmu1; both charts necessary. Not global classification.','T_values':'(25±√481)/2','Y_values':'±(9T−12)','normalized_closed_candidates_per_fixed_t':12,'AS_classes_per_fixed_t_and_sign':2,'full_graded_Aut':'Gm','original_necessities_and_cover':necessary_report,'finite_flags':results,'input_sha256':hashlib.sha256(literal_path.read_bytes()).hexdigest(),'AS_recognition':'Actual scalar-cyclic apolar finite Koszul filtration => E quadratic=A! => original AS4/HS4. No finiteHshortcut.','normalization_transition':'D0chartmu1 usesnewU=d*oldZ,Gnew=d²Gold,fnew=d³fold,Wtilde_new=d³G(1/d)^4Wtilde_old,dualpointweightsd^[0,−1,2,1]. Exactliteralspacesandallcolonsverifiedwithoutseriespremise.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','input_dependencies':{name:hashlib.sha256((ROOT/'research_inputs'/name).read_bytes()).hexdigest()for name in ['scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json','scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz','scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz']},'limitations':['Highdegree generic pivotnorm factors are not yet classified; no allclosedbinaryclaim.','General xa²+yac corrections and other globalstrata/coverage/audits remain open.','Only graded automorphism groups.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE_CLOSED_A0_BINARY_TWELVE_AS_TWO_CLASSES',time.monotonic()-start,flush=True)
