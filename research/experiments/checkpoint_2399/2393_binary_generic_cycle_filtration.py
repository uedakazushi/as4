"""Exact original four-cycle and finite Koszul filtration over the function field."""
from pathlib import Path
import os
src=Path('work/2391_binary_generic_plane_quadratic.py').read_text();exec(compile(src[:src.index('records=')],'work/2391_cycle_setup','exec'))
from flint import nmod_mat
def dec8(cc):
 aa,bb,cc,dd,ee,ff,gg,hh=map(db,cc)
 return NativeQuadraticFraction(G,NativeQuadraticFraction(F,NativeQuadraticFraction(H,aa,bb),NativeQuadraticFraction(H,cc,dd)),NativeQuadraticFraction(F,NativeQuadraticFraction(H,ee,ff),NativeQuadraticFraction(H,gg,hh)))
pd=json.loads(gzip.decompress(Path('work/2391_binary_generic_plane_quadratic.json.gz').read_bytes()));ell0,ell1,bq,cq=[dec8(pd[n])for n in ['ell0','ell1','b','c']]
Q=NativeQuadraticFunctionField(G,bq*bq-4*cq)
def lq(c):return NativeQuadraticFraction(Q,c,G.zero)
q=(-lq(bq)+Q.generator)/2;psi0=[Q.one,lq(ell0)+lq(ell1)*q,q,lq(rho)]
prime=1000000181;em=986098705;rm=296491852;dm=275681;im=int(s.sqrt_mod(-1,prime,all_roots=True)[0])
def sb(c):
 def ev(poly):return sum(int(a.numerator)*pow(int(a.denominator),-1,prime)*pow(3,int(m[0]),prime)for m,a in poly.to_dict().items())%prime
 den=ev(c.den);assert den;return(ev(c.real)+im*ev(c.imag))*pow(den,-1,prime)%prime
def sh(c):return(sb(c.a)+em*sb(c.b))%prime
def sf(c):return(sh(c.a)+rm*sh(c.b))%prime
def sg(c):return(sf(c.a)+dm*sf(c.b))%prime
roots=s.sqrt_mod(sg(Q.square),prime,all_roots=True);assert len(roots)==2;tm=int(roots[0])
def sample(c):return(sg(c.a)+tm*sg(c.b))%prime
RQ=[[lq(c)for c in row]for row in R]
def nextpoint(point,number):
 MM=[[sum((RQ[4*i+j][k]*point[j]for j in range(4)),Q.zero)for k in range(6)]for i in range(4)]
 sampled=[[sample(c)for c in row]for row in MM];EE,rank=nmod_mat(sampled,prime).rref();assert rank==3;cols=[next(j for j in range(6)if EE[k,j])for k in range(3)]
 out=[]
 for deleted in range(4):
  rows=[j for j in range(4)if j!=deleted];value=Q.zero
  for perm in itertools.permutations(range(3)):
   term=Q((-1)**(deleted+sum(perm[i]>perm[j]for i in range(3)for j in range(i+1,3))))
   for i,j in enumerate(perm):term*=MM[rows[i]][cols[j]]
   value+=term
  out.append(value)
 assert out[0].norm();assert all(not sum((out[i]*MM[i][j]for i in range(4)),Q.zero)for j in range(6));iv=Q.one/out[0];out=[c*iv for c in out]
 print('EXACT_ORIGINAL_GENERIC_POINT_KERNEL_PASS',number,'SECONDS',time.monotonic()-begin,flush=True)
 return out
psi1=nextpoint(psi0,0);psi2=nextpoint(psi1,1)
assert psi2==[c.conjugate()for c in psi0]
psi3=[c.conjugate()for c in psi1];cycle=[psi0,psi1,psi2,psi3]
assert psi1[3]==lq(rho.conjugate())
assert len({tuple(sample(c)for c in row)for row in cycle})==4
print('EXACT_GENERIC_FOUR_CYCLE_CLOSED_BY_AUX_CONJUGATION_PASS','SECONDS',time.monotonic()-begin,flush=True)
zeta=(-G(B(t))+G.generator)/2;up=[G.zero,G.one,lift(f)*zeta,G.zero];um=[G.zero,G.one,lift(f)*zeta.conjugate(),G.zero];points=[[lq(c)for c in row]for row in [up,um]]+cycle
def ep(poly):return[[int(m[0]),str(c)]for m,c in poly.to_dict().items()]
def eb(c):return{'real':ep(c.real),'imag':ep(c.imag),'den':ep(c.den)}
def enc8(c):return list(map(eb,comps(c)))
def enc16(c):return[enc8(c.a),enc8(c.b)]
cyclecache={'status':'PASS_EXACT_ORIGINAL_4_CYCLE','points':[list(map(enc16,row))for row in points],'auxiliary_theta_mod':tm,'elapsed_seconds':time.monotonic()-begin}
Path('work/2396_generic_cycle_cache.json.gz').write_bytes(gzip.compress(json.dumps(cyclecache,separators=(',',':')).encode(),9,mtime=0))
print('EXACT_GENERIC_CYCLE_CACHE_READY','SECONDS',time.monotonic()-begin,flush=True)
reference=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json').read_text());subsets={int(j):v for j,v in reference['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in reference['filtration'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()}
wdata=json.loads(gzip.decompress(Path('work/2394_generic_descended_W.json.gz').read_bytes()));wd=[lq(lift(df(c)))for c in wdata['W']]
from apolar_native_quadratic_filtration import certify
def unit(nn):assert nn
result=certify(wd,Q,sample,prime,spaces,points,table,int(reference['full']),unit_callback=unit)
norms=result.pop('pivot_norms');assert len(norms)==197
def ep(poly):return[[int(m[0]),str(c)]for m,c in poly.to_dict().items()]
def eb(c):return{'real':ep(c.real),'imag':ep(c.imag),'den':ep(c.den)}
def enc8(c):return list(map(eb,comps(c)))
def enc16(c):return[enc8(c.a),enc8(c.b)]
report={'status':'PASS','scope':'EXACT generic original 4cycle and finite11ideal197norm Koszulfiltration. By localization gives a common nonempty closedparameter open, NOT all closedt or globalclassification. All exception factors still need inventory.','four_cycle':[list(map(enc16,row))for row in cycle],'points':[list(map(enc16,row))for row in points],'filtration':result,'recorded_nonzero_G8_norms':[enc8(c)for c in norms],'original_point_quadratic_dependency':'work/2391_binary_generic_plane_quadratic.json.gz','elapsed_seconds':time.monotonic()-begin}
raw=json.dumps(report,separators=(',',':')).encode();out=Path('work/'+os.environ.get('AS4_FILTRATION_RESULT_PREFIX','2393_binary_generic_cycle_filtration')+'.json.gz');out.write_bytes(gzip.compress(raw,9,mtime=0));print('PASS GENERIC_BINARY_FINITE_11_IDEAL_KOSZUL_FILTRATION_197_NORMS','BYTES',out.stat().st_size,'SECONDS',time.monotonic()-begin,flush=True)
