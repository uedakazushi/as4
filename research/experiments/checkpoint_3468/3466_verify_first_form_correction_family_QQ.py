"""Original QQ identities for the reconstructed first-form correction family."""
from pathlib import Path
import json,time,sys,math,functools,itertools,sympy as s
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
st=time.monotonic();ip=Path('work/3465_first_form_trace_QQ_proposals.json');d=json.loads(ip.read_text());assert not d['missing']and not d['third_prime_function_mismatches'];zero=fmpq_poly([]);one=fmpq_poly([1]);xp=fmpq_poly([0,1])
def exact(a,b):q,r=divmod(a,b);assert not r;return q
def rf(r):
 a=fmpq_poly([fmpq(c)for c in r['num']]);b=fmpq_poly([fmpq(c)for c in r['den']]);gg=a.gcd(b);return exact(a,gg),exact(b,gg)
ff=list(map(rf,d['charpoly']));gg=[[rf(c)for c in row]for row in d['trace_coordinates']];assert ff[-1]==(one,one);factors={}
for k,(a,b)in enumerate(ff[:12]):
 for q,e in b.factor()[1]:
  q=q/q.leading_coefficient();key=tuple(map(str,q));power=(e+11-k)//(12-k);factors[key]=max(factors.get(key,0),power)
H=one
for co,e in factors.items():H*=fmpq_poly([fmpq(c)for c in co])**e
assert H[0];H/=H[0];S=one
for row in gg:
 for a,b in row:S=exact(S*b,S.gcd(b))
assert S[0];S/=S[0];FC=[a*exact(H**(12-k),b)for k,(a,b)in enumerate(ff)];GC=[[a*exact(S,b)*H**(11-k)for k,(a,b)in enumerate(row)]for row in gg];assert FC[-1]==one
ctx=fmpq_mpoly_ctx.get(('zz','xx'),ordering='lex');zz,xx=ctx.gens()
def native(co):return ctx.from_dict({(k,j):c for k,p in enumerate(co)for j,c in enumerate(p)if c})
F=native(FC);G=list(map(native,GC));HS=native([H]);SS=native([S]);assert (G[11]-SS*F.derivative(0))%F==ctx.constant(0);assert(HS*G[10]-zz*SS*F.derivative(0))%F==ctx.constant(0)
print('PASS_PRIMITIVE_COORDINATE_IDENTITIES','Hdegree',H.degree(),'Sdegree',S.degree(),time.monotonic()-st,flush=True)
base_f=fmpq_poly([p[0]for p in FC]);base_G=[fmpq_poly([p[0]for p in row])for row in GC];assert base_f.degree()==12 and base_f.gcd(base_f.derivative()).degree()==0
# Exact twelve-dimensional algebra of the twelve previously proved AS seeds.
bc=fmpq_mpoly_ctx.get(('om','af','kk'),ordering='lex');om,af,kk=bc.gens();mods=[om**3-1,af**2-bc.constant(fmpq(7,178**2))*(-71+24*kk),kk**2+5]
def red(a):
 for q in mods:a=a%q
 return a
g0=3*(-17+7*kk)/178;expected=[-6*af,om*(29+9*kk)/89,-12*om*af,om**2*(91-27*kk)/89,(-20+3*kk)/89,-2*om**2*af,-om**2*g0,af,om*g0,-2*om*af,-6*om**2*af,bc.constant(1)];z0=expected[10]
def evbase(p):
 a=bc.constant(0)
 for co in reversed(list(p)):a=red(a*z0+co)
 return a
assert not evbase(base_f);den0=evbase(base_f.derivative())
for j in range(12):assert evbase(base_G[j])==red(den0*expected[j])
basis=list(itertools.product(range(3),range(2),range(2)));where={m:i for i,m in enumerate(basis)};power=bc.constant(1);M=fmpq_mat(12,12)
for j in range(12):
 for m,c in power.to_dict().items():M[where[m],j]=c
 power=red(power*z0)
assert M.det();print('PASS_FULL12_AS_SPECIAL_FIBER_RECOGNITION',time.monotonic()-st,flush=True)
x,y=s.symbols('x y',real=True);uniform=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(r for r in uniform['charts']if r['chart']=='v_zero');N=s.Matrix([[s.sympify(c,locals={'x':x,'y':y}).subs(y,0)for c in row]for row in rec['polynomial_kernel']]);NP=[]
for row in N.tolist():
 rr=[]
 for c in row:
  q=s.Poly(c,x,domain=s.QQ);rr.append(fmpq_poly([fmpq(str(q.nth(i)))for i in range(max(0,q.degree())+1)]))
 NP.append(rr)
CC=[];content=None
for row in NP:
 co=[sum((row[j]*GC[j][k]for j in range(12)),zero)for k in range(12)];CC.append(co)
 for c in co:
  if c:content=c if content is None else content.gcd(c)
assert content and content[0];CC=[[exact(c,content)for c in row]for row in CC];C=[[ctx.constant(0)for j in range(12)]for i in range(12)]
for co,(i,j)in zip(CC,PAIRS):C[i][j]=native(co);C[j][i]=-C[i][j]
print('FRESH_ORIGINAL_POLYNOMIAL_C_READY','content_degree',content.degree(),'maxterms',max(len(q.to_dict())for row in C for q in row),time.monotonic()-st,flush=True)
@functools.lru_cache(None)
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:]))%F*(-1 if j%2==0 else 1)for j in range(1,len(ix))),ctx.constant(0))%F
for j,tail in enumerate(itertools.combinations(range(6,12),2)):
 assert not pf(tuple(range(6))+tail),('NONZERO_ORIGINAL_BORDER',j);print('PASS_ORIGINAL_QQ_FAMILY_BORDER',j+1,time.monotonic()-st,flush=True)
PP=pf(tuple(range(6)))
def xzero(q):
 dd={}
 for (u,v),c in q.to_dict().items():
  if not v:dd[int(u)]=dd.get(int(u),fmpq(0))+c
 return fmpq_poly([dd.get(j,0)for j in range(max(dd,default=0)+1)])
assert xzero(PP).gcd(base_f).degree()==0
# Full finite projection normalizer acts by x->r²x, z->r*z (r6=1).
weights=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[(weights[PAIRS[i][0]]+weights[PAIRS[i][1]])%6 for i in rec['compact_free_rows']];assert(vc[10]-vc[11])%6==1
assert all((u+2*v)%6==0 for u,v in F.monoms());assert all(not c or j%3==0 for j,c in enumerate(H));assert all(not c or j%3==0 for j,c in enumerate(S))
for j,q in enumerate(G):assert all((u+2*v-(vc[j]-4))%6==0 for u,v in q.monoms())
report={'status':'PASS_ORIGINAL_QQ_FIRST_FORM_CORRECTION_FAMILY_AND12_AS_SPECIAL_SEEDS','projection':'Q=b²+c²+x*a², x transcendental for genericAS conclusion','charpoly_degree':12,'full_original_Schur_Pf_identities':15,'P_unit_generic_by_special_etale_gcd':True,'separable_finite_rank12_cover_near_x0':True,'all12_closed_x0_fibers_match_known_binary_AS_seeds':True,'special_seed_power_basis_determinant_nonzero':True,'original_compact_dimension':12,'integral_primitive_scale_H':list(map(str,H)),'common_trace_denominator_S':list(map(str,S)),'common_C_content':list(map(str,content)),'whole_projection_normalizer_action':'(x,z)->(r²x,r*z), r6=1','complete_constructed_family_invariants':['x/z²','z6'],'generic_fixed_projection_constructed_AS_classes':6,'all_constructed_generic_graded_Aut':'Gm','AS_argument_pending_written_integration':'Finite-etaleapolarFrobeniusfamilylocallyfree14641, all12specialseedsKoszul; degreewisebarsemicontinuity givesgeometricgenericKoszul=>actualquadraticdual=>AS4. DoesNOTassertallclosedxAS.','limitations':['No complete first-form candidate exhaustion.','No common closed Koszul open asserted.','Fixedx1newcandidatesASnotdeducedfromgenericAS.','Fullthirdform/globalAS4coverage andindependent audits/noveltyremainOPEN.'],'seconds':time.monotonic()-st};Path('work/3466_first_form_correction_QQ_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],time.monotonic()-st,flush=True)
