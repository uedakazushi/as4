from pathlib import Path
src=Path('work/4110_u_seven_auxiliary_quadratic.py').read_text();exec(compile(src,'t_axis_point_setup','exec'))
print('AUXILIARY_POINT_DISCRIMINANT_ZERO',not bool(Q.square),flush=True)
for candidate_prime in sp.primerange(1009,10000):
 if candidate_prime%4!=1:continue
 prime=int(candidate_prime);imroots=sp.sqrt_mod(-1,prime,all_roots=True);dmroots=sp.sqrt_mod(7,prime,all_roots=True);jmroots=sp.sqrt_mod(3,prime,all_roots=True);emroots=sp.sqrt_mod(2,prime,all_roots=True)
 if not(imroots and dmroots and jmroots and emroots):continue
 imod=int(imroots[0]);dm=int(dmroots[0]);jm=int(jmroots[0]);em=int(emroots[0]);qroots=sp.sqrt_mod(sample(Q.square),prime,all_roots=True)
 if qroots:break
assert qroots;qm=int(qroots[0]);sampleF=sample
def sampleQ(c):return(sampleF(c.a)+qm*sampleF(c.b))%prime
normal=psi0[0]+psi0[3];assert normal.norm();psi0=[c/normal for c in psi0]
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
 normal=out[0]+out[3];assert normal.norm();out=[c/normal for c in out];assert all(not sum((out[i]*MM[i][j]for i in range(4)),Q.zero)for j in range(6));print('EXACT_T_AXIS_POINT_KERNEL',number,time.monotonic()-begin,flush=True);return out
psi1=nextpoint(psi0,0);psi2=nextpoint(psi1,1);assert psi2==[c.conjugate()for c in psi0];psi3=[c.conjugate()for c in psi1];assert nextpoint(psi2,2)==psi3 and nextpoint(psi3,3)==psi0
points=[[lq(c)for c in v]for v in[up,um]]+[psi0,psi1,psi2,psi3]
print('PASS_EXACT_T_AXIS_ORIGINAL_FOUR_CYCLE',time.monotonic()-begin,flush=True)
FC=[[sum((frame[i][j]*C[j][k]for j in range(12)),F.zero)for k in range(12)]for i in range(16)];W=[[sum((FC[i][k]*frame[j][k]for k in range(12)),F.zero)for j in range(16)]for i in range(16)];wd=[lq(c)for row in W for c in row]
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));subsets={int(j):v for j,v in ref['ideal_point_subsets'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
from apolar_native_quadratic_filtration import certify
result=certify(wd,Q,sampleQ,prime,spaces,points,table,int(ref['full']));norms=result.pop('pivot_norms');assert len(norms)==197
import functools
@functools.lru_cache(None)
def principal_pf(ix):
 if not ix:return F.one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*principal_pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
P=principal_pf(tuple(range(6)));pn=P.norm().norm().norm();assert pn

def enc8(c):return[enc4(c.a),enc4(c.b)]
report={'status':'PASS_EXACT_GENERIC_T_AXIS_FINITE_KOSZUL_FILTRATION_ONLY','scope':'Exact closedu7; branch0 f0w1,branch1f1w=-1/t; not whole original candidate exhaustion','sample':[prime,nm,imod,dm,em,qm],'points':[[enc8(c)for c in row]for row in points],'filtration':result,'pivot_norms':[enc4(c)for c in norms],'principal_Pf_norm':eb(pn),'seconds':time.monotonic()-begin};Path('work/4110_branch'+str(branch)+'_exact_filtration.json').write_text(json.dumps(report,separators=(',',':'))+'\n');print('PASS_EXACT_T_AXIS_FINITE_KOSZUL_FILTRATION_197_NORMS',time.monotonic()-begin,flush=True)
