"""Replay original QQ[t,v] Pfaffian identities; no modular inference.

This proves the four necessary B quadrics and excludes B=0. It does
not yet prove that the constructed generic family exhausts candidates.
"""
import sys,json,gzip,time,hashlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import sympy as s
from flint import fmpq
from scalar_quarter_native_pfaffians import native_pfaffians
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_two_point_balanced_nondeg_binary_necessity'
ip=ROOT/'research_inputs'/(SLUG+'.json.gz')
data=json.loads(gzip.decompress(ip.read_bytes()));start=time.monotonic()
t=s.Symbol('t',real=True);v=s.symbols('v:12');T=t*t;A=T*T-25*T+36;BB=T*T-23*T+40
N=s.Matrix([[s.sympify(c,locals={'t':t})for c in row]for row in data['kernel_record']['kernel']])
native=native_pfaffians(N,(t,),());cx=native['context'];gg=cx.gens();P=native['SS']
D=3*v[1]+2*v[8];ell=-v[1]+2*v[8];LB=4*v[2]+4*(T-6)*v[9]+t*(T-6)*D
quads=[LB*v[2],LB*v[9],16*A*v[9]**2+8*t*BB*v[9]*D+(T-1)*(T*T-20*T+28)*D**2,2*A*ell**2-(T-4)*((T*T-8*T+10)*D**2+4*t*(T-8)*v[9]*D)]
def polynomial(q):return cx.from_dict({tuple(map(int,m)):fmpq(int(c.p),int(c.q))for m,c in s.Poly(s.expand(q),*v,t,domain=s.QQ).terms()})
w=data['B_witness'];sources={}
for j in sorted({j for identity in w['identities']for j,c in identity}):
 meta=w['base_source_metadata'][j];q=native['pfaffian'](tuple(meta['pfaffian_indices']))*gg[meta['top_multiplier']]
 q=q/next(iter(q.to_dict().values()))*gg[12]**meta['parameter_shift']
 assert hashlib.sha256(str(q).encode()).hexdigest()==w['source_hashes'][str(j)],j
 sources[j]=q
for k,identity in enumerate(w['identities']):
 total=sum((sources[j]*fmpq(c)for j,c in identity),cx.constant(0))
 assert total==P*(gg[12]**2-2)*polynomial(quads[k]),k
 print('ORIGINAL_QQ_T_V_NECESSARY_B_QUADRIC_PASS',k,flush=True)
remaining=[0,3,4,5,6,7,10,11];boundary=native_pfaffians(N[:,remaining],(t,),());cc=boundary['context'];gen=cc.gens();w=data['boundary_witness'];sources={}
for j in sorted({j for identity in w['identities']for j,c in identity}):
 ix,power=w['source_metadata'][j];q=boundary['pfaffian'](tuple(ix));q=q/next(iter(q.to_dict().values()))*gen[8]**power
 assert hashlib.sha256(str(q).encode()).hexdigest()==w['source_hashes'][str(j)],j
 sources[j]=q
for k,identity in enumerate(w['identities']):
 total=sum((sources[j]*fmpq(c)for j,c in identity),cc.constant(0));assert total==boundary['SS']*gen[[0,2,5,7][k]],k
 print('ORIGINAL_QQ_T_AD_BZERO_A_LINEAR_PASS',k,flush=True)
# Original-frame reflection is independently computed, rather than assumed
# from the constructed family's action. It exchanges A and D unimodularly.
from scalar_quarter_fixed_projection_kernel import Y,PAIRS
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
a,b,c,d=Y;frame=s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c+t*b*c]],*[s.I*q for q in WEDGES])
J=s.zeros(4)
for j in range(4):J[3-j,j]=1
action=s.kronecker_product(J,J);H=((frame.T*frame).inv()*frame.T*action*frame).applyfunc(s.cancel)
assert(action*frame-frame*H).applyfunc(s.expand)==s.zeros(16,12)
assert H[6:,:6]==s.zeros(6)and H[:6,6:]==s.zeros(6)and H[:6,:6].det()==1
lookup={pair:j for j,pair in enumerate(PAIRS)};transformed=[]
for i,j in PAIRS:
 row=s.zeros(1,12)
 for k in range(12):
  for l in range(k+1,12):
   co=H[i,k]*H[j,l]-H[i,l]*H[j,k]
   if co:row+=co*N[lookup[(k,l)],:]
 transformed.append(row)
JN=s.Matrix.vstack(*transformed);free=data['kernel_record']['free'];M=(N[free,:].inv()*JN[free,:]).applyfunc(s.expand)
assert(N*M-JN).applyfunc(s.expand)==s.zeros(66,12)
AA=[0,4,7,11];DD=[3,5,6,10];BC=[1,2,8,9]
assert M.extract(AA,AA+BC)==s.zeros(4,8)and M.extract(DD,DD+BC)==s.zeros(4,8)
assert M.extract(BC,AA+DD)==s.zeros(4,8)
assert s.simplify(M.extract(AA,DD).det())in [1,-1]
assert(M*M-s.eye(12)).applyfunc(s.expand)==s.zeros(12)
print('ORIGINAL_J_BZERO_A_D_EXCHANGE_UNIMODULAR_ALL_T_PASS',flush=True)
# Generic deduction: D=0 forces v9=ell=0 by q2/q3, then v1=v8=0,
# and q0 forces v2=0; B=0 was excluded above. Thus normalize D=1.
# q2 has nonzero constant term generically, so v9 is a unit; q1
# gives LB=0. Its two mu roots and q3's two ell roots are exactly
# the four B points used by the constructed family.
disc=s.factor((8*t*BB)**2-4*16*A*(T-1)*(T*T-20*T+28))
assert s.expand(disc-2304*(T-4)*(4*T-7))==0
report={'status':'PASS','scope':'Four necessary original QQ[t,v] B quadrics; B=0 empty for all t; generic D=1 B coordinates exactly four points. Ambient A/D completeness and closed special fibers remain open.','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'B_identities':4,'B_multiplier':'t²-2','boundary_identities':4,'boundary_multiplier':'1','all_t_J_block_determinant':str(s.factor(M.extract(AA,DD).det())),'generic_B_points':4,'elapsed_seconds':time.monotonic()-start}
if globals().get('AS4_WRITE_CERTIFICATE',True):
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n')
print('PASS GENERIC_BINARY_B_NECESSITY_AND_ALL_T_BZERO_EXCLUSION',flush=True)
