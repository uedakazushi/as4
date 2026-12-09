"""Entire closed K0 binary fibers: exact original necessities, finite flags, two AS4 classes."""
import sys,json,gzip,runpy,time,itertools,hashlib
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
ROOT=Path(__file__).resolve().parents[1]
start=time.monotonic();ns=runpy.run_path(str(ROOT/'code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py'),init_globals={'AS4_WRITE_CERTIFICATE':False});literal_path=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_witness_pole_data.json.gz';literal=json.loads(gzip.decompress(literal_path.read_bytes()))
assert hashlib.sha256((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_bytes()).hexdigest()==literal['original_kernel_input_sha256']
from scalar_quarter_binary_K0_exact_necessities import verify_AD,verify_cover
necessary_report={'AD':verify_AD(ROOT,literal),'cover':verify_cover(ns,ROOT,literal)}
pd=json.loads(gzip.decompress((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz').read_bytes()));limits=literal['limits'];K=s.QQ.algebraic_field(s.I,s.sqrt(86),s.sqrt(114),s.sqrt(209));ii=K.from_sympy(s.I);tt=K.from_sympy((3*s.sqrt(209)+2*s.I*s.sqrt(86))/25);eta0=K.from_sympy((-33*s.sqrt(209)+378*s.I*s.sqrt(86))/625);delta=K.from_sympy((2*s.sqrt(114)+3*s.I*s.sqrt(209)*s.sqrt(86)/s.sqrt(114))/25);k4theta=K.from_sympy(s.sqrt(209)+s.I*s.sqrt(86));PREC=8
assert s.expand(K.ext.as_expr()-(s.I+s.sqrt(86)+s.sqrt(114)+s.sqrt(209)))==0
class Adapter:
 zero=K.zero;one=K.one
 def __call__(self,v):return v if isinstance(v,type(K.one))else K.convert(v)
def dk(co):return sum((K.convert(s.Rational(c))*k4theta**(len(co)-1-j)for j,c in enumerate(co)),K.zero)
results=[]
for record in [r for r in limits['results']if r['F_limits_all_removable']]:
 sign=record['eta_sign'];eta=sign*eta0;S=dk(record['r_square']);quad=record['r']=='quadratic_generator';E=NativeQuadraticFunctionField(Adapter(),S)if quad else Adapter();rr=E.generator if quad else K.from_sympy(s.sympify(record['r']));T=tt*tt;mu=(-tt*(T*T-23*T+40)+6*eta)/(4*(T*T-25*T+36));lam=-(T-6)*(mu+tt/4)
 def decode(co):return NativeQuadraticFraction(E,dk(co['a']),dk(co['b']))if quad else dk(co['a'])
 Fs={int(j):decode(c)for j,c in record['F_limits'].items()};Gs={int(j):decode(c)for j,c in record['G_values'].items()};ff=decode(record['f']);assert ff and(not quad or ff.norm())
 def param(co,gaussian=False):return E(sum((K.from_sympy(c)*tt**int(m[0])for m,c in s.Poly(co,ns['t'],domain=s.QQ_I if gaussian else s.QQ).terms()),K.zero))
 N=[[param(c)for c in row]for row in ns['N']];KA=ns['CubicAlgebra'](E,ff);z=KA.generator;zinv=z**2*KA(E.one/ff);v=[KA.zero]*12;Bv={1:(E.one-rr)/4,2:E(lam),8:(E.one+3*rr)/8,9:E(mu)}
 for j,c in Bv.items():v[j]=KA(c)
 for j,c in Fs.items():v[j]=z*KA(c)
 for j,c in Gs.items():v[j]=zinv*KA(c)
 v[11]=z;CC=[[KA.zero]*12 for i in range(12)]
 for row,(i,j)in zip(N,ns['PAIRS']):CC[i][j]=sum((KA(c)*v for c,v in zip(row,v)),KA.zero);CC[j][i]=-CC[i][j]
 frame=[[(j,param(co,True))for j,co in enumerate(row)if co]for row in ns['frame'].tolist()];weights=[0,-1,2,1];wd=[]
 for row in range(16):
  for col in range(16):
   ww=sum((KA(a)*CC[i][j]*KA(b)for i,a in frame[row]for j,b in frame[col]),KA.zero);a,b=divmod(row,4);c,d=divmod(col,4);exponent=2-sum(weights[j]for j in [a,b,c,d]);ww=ww*(z**exponent if exponent>=0 else zinv**(-exponent));assert not ww.co[1]and not ww.co[2];wd.append(ww.co[0])
 print('K0_EXACT_ORIGINAL_CUBIC_W_DESCENT_BUILT',sign,'SECONDS',time.monotonic()-start,flush=True)

 saved=next(c for c in literal['flags']['cases']if c['eta_sign']==sign)
 def kconst(co):return sum((K.convert(s.Rational(c))*kappa**(len(co)-1-j)for j,c in enumerate(co)),K.zero)
 kappa=K.from_sympy(K.ext.as_expr())
 def econ(co):return NativeQuadraticFraction(E,kconst(co[0]),kconst(co[1]))if quad else kconst(co[0])
 D0=econ(saved['D0']);assert D0 and(not quad or D0.norm());Q=NativeQuadraticFunctionField(E,D0)
 def liftQ(co):return NativeQuadraticFraction(Q,co,E.zero)
 points=[[NativeQuadraticFraction(Q,econ(co[0]),econ(co[1]))for co in row]for row in saved['points']];wq=list(map(liftQ,wd));assert wd==list(map(econ,saved['wd']))
 assert points[:2]==[[Q.zero,Q.one,liftQ(ff*E((-tt+delta)/2)),Q.zero],[Q.zero,Q.one,liftQ(ff*E((-tt-delta)/2)),Q.zero]]
 prime,im,m86,m114,m209,kk,rm,tm=saved['embedding'];assert s.isprime(prime)and im*im%prime==prime-1 and m86*m86%prime==86 and m114*m114%prime==114 and m209*m209%prime==209
 def sampleK(co):
  out=0
  for a in co.to_list():out=(out*kk+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
  return out
 def sampleE(co):return(sampleK(co.a)+rm*sampleK(co.b))%prime if quad else sampleK(co)
 assert not quad or rm*rm%prime==sampleK(S)
 assert tm*tm%prime==sampleE(D0)
 def sample(co):return(sampleE(co.a)+tm*sampleE(co.b))%prime
 relations=[[wq[16*i+j]for j in range(6)]for i in range(16)]
 for j in range(4):
  point=points[2+j];target=points[2+(j+1)%4];MM=[[sum((relations[4*i+l][k]*point[l]for l in range(4)),Q.zero)for k in range(6)]for i in range(4)]
  assert all(not sum((target[i]*MM[i][k]for i in range(4)),Q.zero)for k in range(6)),('ActualClosedPointEdge',sign,j)
  assert nmod_mat([[sample(co)for co in row]for row in MM],prime).rank()==3
 subsets={int(j):v for j,v in pd['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in pd['filtration'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()}
 def unit(nn):assert nn and(not quad or nn.norm())
 fil=certify(wq,Q,sample,prime,spaces,points,table,int(pd['full']),unit_callback=unit);norms=fil.pop('pivot_norms');assert len(norms)==197 and all(nn and(not quad or nn.norm())for nn in norms)

 results.append({'eta_sign':sign,'status':'PASS','r_quadratic':quad,'original_point_edges':4,'verified_nonzero_pivot_norms':197,'filtration':fil,'original_GL_coefficients':256,'AS_basefield_degree':16,'embedding_for_pivots_only':saved['embedding']});print('PASS K0_EXACT_FINITE_KOSZUL_FLAG',sign,'SECONDS',time.monotonic()-start,flush=True)
import hashlib
SLUG='scalar_quarter_two_point_balanced_nondeg_binary_witness_pole_complete'
necessary_path=ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_binary_necessity_certificate.json';necessary=json.loads(necessary_path.read_text());assert necessary['status']=='PASS'
necessary_input=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_necessity.json.gz';assert hashlib.sha256(necessary_input.read_bytes()).hexdigest()==necessary['input_sha256']
assert len(results)==2 and len(necessary_report['cover'])==2
report={'status':'PASS','scope':'ENTIRE closed K0=625T²−3074T+7921=0 binary projection fibers: exactly12 normalized rank6 P-unit scalar-cyclic tops per fixedt, ALL AS4/HS4, TWO full classes per Nakayama sign, full gradedAutGm. Original v11-gauge pole resolved by fullJ. Not global classification.','T_values':'(1537±12i√17974)/625','Y_values':'±(-85707±1068i√17974)/15625 with inner sign matching T','normalized_closed_candidates_per_fixed_t':12,'AS_classes_per_fixed_t_and_sign':2,'full_graded_Aut':'Gm','original_necessities_and_cover':necessary_report,'finite_flags':results,'input_sha256':hashlib.sha256(literal_path.read_bytes()).hexdigest(),'AS_recognition':'Actual scalar-cyclic apolar finite Koszul filtration => E quadratic=A! => original AS4/HS4. No finiteHshortcut.','gauge_pole':'One r root has v11zero; full original J takes it bijectively to the verified good-gauge root, so no candidate omitted.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','input_dependencies':{name:hashlib.sha256((ROOT/'research_inputs'/name).read_bytes()).hexdigest()for name in ['scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json','scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz','scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz']},'limitations':['Remaining closed A=0 fibers, highdegreepivotnormfactors/generalcorrections and globalcoverage/audits remain open.','Only graded automorphism groups.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE_CLOSED_K0_BINARY_TWELVE_AS_TWO_CLASSES',time.monotonic()-start,flush=True)
