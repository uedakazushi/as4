"""A finite Koszul certificate and a common nonempty closed-parameter open.

The exceptional closed parameters are not classified by this verifier.
"""
import sys,json,gzip,time,hashlib,runpy,itertools
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import sympy as s
from flint import fmpq,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
ROOT=Path(__file__).resolve().parents[1];start=time.monotonic()
ns=runpy.run_path(str(ROOT/'code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py'),init_globals={'AS4_WRITE_CERTIFICATE':False})
B,H,F,t,f=[ns[n]for n in ['B','H','F','t','f']]
SLUG='scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open';ip=ROOT/'research_inputs'/(SLUG+'.json.gz');data=json.loads(gzip.decompress(ip.read_bytes()))
def polynomial(pp):return B.context.from_dict({(e,):fmpq(c)for e,c in pp})
def base(co):return GaussianMultivariateFraction(B,polynomial(co['real']),polynomial(co['imag']),polynomial(co['den']),False)
def field4(co):
 a,b,c,d=map(base,co);return NativeQuadraticFraction(F,NativeQuadraticFraction(H,a,b),NativeQuadraticFraction(H,c,d))
G=NativeQuadraticFunctionField(F,F(B(t*t-4)))
def lift4(c):return NativeQuadraticFraction(G,c,F.zero)
def field8(co):return NativeQuadraticFraction(G,field4(co[:4]),field4(co[4:]))
rho=NativeQuadraticFraction(G,field4(data['rho'][0]),field4(data['rho'][1]));pd=data['point_quadratic'];ell0,ell1,bq,cq=[field8(pd[n])for n in ['ell0','ell1','b','c']]
Q=NativeQuadraticFunctionField(G,bq*bq-4*cq);assert Q.square
def lift8(c):return NativeQuadraticFraction(Q,c,G.zero)
def field16(co):return NativeQuadraticFraction(Q,field8(co[0]),field8(co[1]))
points=[[field16(c)for c in row]for row in data['points']];assert len(points)==6
zeta=(-G(B(t))+G.generator)/2;nil=[[G.zero,G.one,lift4(f)*zeta,G.zero],[G.zero,G.one,lift4(f)*zeta.conjugate(),G.zero]]
assert points[:2]==[[lift8(c)for c in row]for row in nil]
q=(-lift8(bq)+Q.generator)/2
assert points[2]==[Q.one,lift8(ell0)+lift8(ell1)*q,q,lift8(rho)]
assert points[4]==[c.conjugate()for c in points[2]]and points[5]==[c.conjugate()for c in points[3]]
assert points[3][3]==lift8(rho.conjugate())
prime,im,em,rm,dm,tm=data['embedding'];assert s.isprime(prime)and im*im%prime==prime-1
def sampleB(c):
 def ev(poly):return sum(int(a.numerator)*pow(int(a.denominator),-1,prime)*pow(3,int(m[0]),prime)for m,a in poly.to_dict().items())%prime
 den=ev(c.den);assert den;return(ev(c.real)+im*ev(c.imag))*pow(den,-1,prime)%prime
def sampleH(c):return(sampleB(c.a)+em*sampleB(c.b))%prime
def sampleF(c):return(sampleH(c.a)+rm*sampleH(c.b))%prime
def sampleG(c):return(sampleF(c.a)+dm*sampleF(c.b))%prime
def sample(c):return(sampleG(c.a)+tm*sampleG(c.b))%prime
assert em*em%prime==sampleB(H.square)and rm*rm%prime==sampleH(F.square)
assert dm*dm%prime==5 and tm*tm%prime==sampleG(Q.square)
wd=[lift8(lift4(c))for c in ns['descended']];relations=[[wd[16*i+j]for j in range(6)]for i in range(16)]
assert nmod_mat([[sample(c)for c in row]for row in relations],prime).rank()==6
point_minors=[]
for j in range(4):
 p=points[2+j];target=points[2+(j+1)%4]
 MM=[[sum((relations[4*i+l][k]*p[l]for l in range(4)),Q.zero)for k in range(6)]for i in range(4)]
 assert all(not sum((target[i]*MM[i][k]for i in range(4)),Q.zero)for k in range(6))
 if j<2:
  EE,rank=nmod_mat([[sample(c)for c in row]for row in MM],prime).rref();assert rank==3;cc=[next(k for k in range(6)if EE[i,k])for i in range(3)];rows=[1,2,3];det=Q.zero
  for perm in itertools.permutations(range(3)):
   term=Q((-1)**sum(perm[a]>perm[b]for a in range(3)for b in range(a+1,3)))
   for a,b in enumerate(perm):term*=MM[rows[a]][cc[b]]
   det+=term
  assert det.norm();point_minors.append({'point':j,'rows':rows,'columns':cc})
 print('ORIGINAL_GENERIC_POINT_FOUR_CYCLE_EDGE_PASS',j,flush=True)
assert len({tuple(sample(c)for c in row)for row in points[2:]})==4
subsets={int(j):v for j,v in data['ideal_point_subsets'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};table={int(j):tuple(v)for j,v in data['filtration'].items()}
# G/k(i)(t) is a field of degree eight: Delta is nonsquare; Norm(r²)
# contains the nonsquare L=t4-8t²+25; delta is neither in H nor in H(r)
# since Norm(r²/(t²-4))=L/A² is nonsquare. A nonzero G element therefore
# has nonzero base norm. Q can be an etale product; det.norm()!=0 in G
# verifies units simultaneously on both auxiliary root components.
def generic_unit(nn):assert nn
fil=certify(wd,Q,sample,prime,spaces,points,table,int(data['full']),unit_callback=generic_unit)
norms=fil.pop('pivot_norms');assert len(norms)==197
cover_path=ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_binary_generic_complete_certificate.json';cover=json.loads(cover_path.read_text());assert cover['status']=='PASS'and cover['normalized_generic_candidates']==12
cover_input=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz';assert hashlib.sha256(cover_input.read_bytes()).hexdigest()==cover['input_sha256']
report={'status':'PASS','scope':'Finite original 11-ideal Koszul filtration over a finite etale function-field algebra. There exists a COMMON NONEMPTY ZARISKI OPEN of CLOSED t on which all12 binary candidates are AS4; after excluding0 and symmetrizing t->-t, exactly2classes/fixedt, full elliptic invariants and gradedAutGm. Exceptional closed parameters/global classification remain open.','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_four_cycle_edges':4,'original_point_rank3_minors':point_minors,'field':'QQ(i)(t,eta,r,delta)[theta]/(theta²-(b²-4c));delta²=t²-4; irreducibility of auxiliary quadratic not assumed','filtration':fil,'verified_nonzero_G8_pivot_norms':197,'generic_cover_dependency_sha256':hashlib.sha256(cover_path.read_bytes()).hexdigest(),'common_open_proof':'Invert coordinate denominators, tower discriminant norms and the base norms of the finite197 nonzero pivot norms. Further shrink by finite original quadratic-dual degree3/4/5 rank/Frobenius conditions and finite generic candidate-cover identities. All are nonzero at the generic point, giving a single nonzero parameter polynomial. This is finite, unlike intersection of infinitely many bar-complex opens. Exact exceptional-factor inventory not completed.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['No classification of the finite exceptional closed parameters.','Common open proved to exist; minimal exception factors not yet enumerated.','General xa²+yac corrections and other global strata/coverage/audits remain open.','Only graded automorphism group.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS GENERIC_BINARY_FINITE_KOSZUL_FILTRATION_COMMON_CLOSED_PARAMETER_OPEN',time.monotonic()-start,flush=True)
