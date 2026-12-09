from pathlib import Path
src=Path('work/3680_axis_auxiliary_quadratic.py').read_text();exec(compile(src,'axis_point_setup','exec'))
# Find an embedding to select minors only; every identity is checked over the exact tower.
for candidate_prime in sp.primerange(1009,3000):
 if candidate_prime%4!=1:continue
 prime=int(candidate_prime);imod=int(sp.sqrt_mod(-1,prime,all_roots=True)[0]);fmroots=sp.sqrt_mod(sh(F.square),prime,all_roots=True)
 if not fmroots:continue
 fm=int(fmroots[0]);qroots=sp.sqrt_mod(sample(Q.square),prime,all_roots=True)
 if qroots:break
assert qroots;qm=int(qroots[0]);sampleF=sample
def sampleQ(c):return(sampleF(c.a)+qm*sampleF(c.b))%prime
RQ=[[lq(c)for c in row]for row in R]
def nextpoint(v,number):
 MM=[[sum((RQ[4*i+j][k]*v[j]for j in range(4)),Q.zero)for k in range(6)]for i in range(4)];EE,rank=nmod_mat([[sampleQ(c)for c in row]for row in MM],prime).rref();assert rank==3;cols=[next(j for j in range(6)if EE[k,j])for k in range(3)];out=[]
 for deleted in range(4):
  rows=[j for j in range(4)if j!=deleted];val=Q.zero
  for pm in itertools.permutations(range(3)):
   co=Q((-1)**(deleted+sum(pm[i]>pm[j]for i in range(3)for j in range(i+1,3))))
   for i,j in enumerate(pm):co*=MM[rows[i]][cols[j]]
   val+=co
  out.append(val)
 assert out[0].norm();out=[c/out[0]for c in out];assert all(not sum((out[i]*MM[i][j]for i in range(4)),Q.zero)for j in range(6));print('EXACT_AXIS_POINT_KERNEL',number,time.monotonic()-begin,flush=True);return out
psi1=nextpoint(psi0,0);psi2=nextpoint(psi1,1);assert psi2==[c.conjugate()for c in psi0];psi3=[c.conjugate()for c in psi1];assert nextpoint(psi2,2)==psi3 and nextpoint(psi3,3)==psi0
points=[[lq(c)for c in v]for v in[up,um]]+[psi0,psi1,psi2,psi3];assert len({tuple(sampleQ(c)for c in v)for v in points})==6
print('PASS_EXACT_AXIS_ORIGINAL_FOUR_CYCLE',time.monotonic()-begin,flush=True)
FC=[[sum((frame[i][j]*C[j][k]for j in range(12)),F.zero)for k in range(12)]for i in range(16)];W=[[sum((FC[i][k]*frame[j][k]for k in range(12)),F.zero)for j in range(16)]for i in range(16)];wd=[lq(c)for row in W for c in row]
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));subsets={int(j):v for j,v in ref['ideal_point_subsets'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
from apolar_native_quadratic_filtration import certify
result=certify(wd,Q,sampleQ,prime,spaces,points,table,int(ref['full']));norms=result.pop('pivot_norms');assert len(norms)==197
import functools
@functools.lru_cache(None)
def principal_pf(ix):
 if not ix:return F.one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*principal_pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
P=principal_pf(tuple(range(6)));pn=P.norm().norm();assert pn
# Finite norm to QQ(i)(h); multiplying numerators and denominators gives a uniform exclusion polynomial.
excluded={}
def remember(poly):
 assert poly
 if poly.is_constant():return
 q=poly/poly.leading_coefficient();excluded[str(q)]=int(q.degrees()[0])
def regular_base(c):remember(c.den)
def regular_H(c):
 regular_base(c.a);regular_base(c.b)
def regular_F(c):
 regular_H(c.a);regular_H(c.b)
def regular_Q(c):
 regular_F(c.a);regular_F(c.b)
for value in [H.square]:
 regular_base(value);remember(value.real*value.real+value.imag*value.imag)
for value in [F.square]:
 regular_H(value);n=value.norm();remember(n.den);remember(n.real*n.real+n.imag*n.imag)
for value in [Q.square]:
 regular_F(value);n=value.norm().norm();remember(n.den);remember(n.real*n.real+n.imag*n.imag)
for value in [2*hh**3+1,4*hh**3+1,8*hh**9+36*hh**6+36*hh**3+9]:
 remember(value.real)
regular_H(f2den)
n=f2den.norm();remember(n.real*n.real+n.imag*n.imag)
for value in V:regular_F(value)
for row in C+frame+R+W:
 for value in row:regular_F(value)
for row in points:
 for value in row:regular_Q(value)
for nn in norms+[P]:
 value=nn.norm().norm();assert value
 remember(value.den);remember(value.real*value.real+value.imag*value.imag)
def enc8(c):return[enc4(c.a),enc4(c.b)]
report={'status':'PASS_EXACT_AXIS_FOUR_CYCLE_AND_FINITE_11_IDEAL_KOSZUL_FILTRATION','scope':'Constructed first-form x-axis family, generic h; localization gives common nonempty closed-parameter Koszul AS open. No allclosed or ambient exhaustion.','embedding':[prime,hm,imod,km,fm,qm],'principal_Pf_norm':eb(pn),'points':[[enc8(c)for c in v]for v in points],'filtration':result,'pivot_norms':[enc4(c)for c in norms],'excluded_polynomials':sorted(excluded),'excluded_polynomial_count':len(excluded),'excluded_max_degree':max(excluded.values()),'seconds':time.monotonic()-begin};Path('work/3681_axis_cycle_filtration.json').write_text(json.dumps(report,separators=(',',':'))+'\n');print('PASS_EXACT_AXIS_FINITE_KOSZUL_FILTRATION_197_NORMS',time.monotonic()-begin,flush=True)
