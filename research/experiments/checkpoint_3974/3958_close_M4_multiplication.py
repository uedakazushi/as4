from pathlib import Path
import json,time,functools
from flint import nmod_mat
st=time.monotonic();D=json.loads(Path('work/3957_Pzero_M4_data.json').read_text());p=D['prime'];mons=[tuple(m)for m in D['monomials']];idx={m:i for i,m in enumerate(mons)};fr=D['free_columns'];piv=D['pivot_columns'];coeff=D['rref_free_coefficients'];pividx={j:i for i,j in enumerate(piv)};n=len(fr);Z=[0]*n
def red(ex):
 m=tuple(ex)+(4-sum(ex),);j=idx[m]
 if j in fr:return [int(k==fr.index(j))for k in range(n)]
 return [(-c)%p for c in coeff[pividx[j]]]
basis=[tuple(mons[j][:8])for j in fr];mm=[]
for k in range(8):
 cols=[]
 for b in basis:
  ex=list(b);ex[k]+=1;cols.append(red(ex))
 mm.append(nmod_mat([[cols[j][i]for j in range(n)]for i in range(n)],p))
rows=[]
for i in range(8):
 for j in range(i):
  a=mm[i]*mm[j]-mm[j]*mm[i]
  rows.extend([[int(a[k,l])for k in range(n)]for l in range(n)])
K,r=nmod_mat(rows,p).rref();K=nmod_mat([[int(K[i,j])for j in range(n)]for i in range(r)],p);print('COMMUTATOR_RELATION_RANK',r,flush=True)
for step in range(15):
 rows=[[int(K[i,j])for j in range(n)]for i in range(r)]
 for A in mm:
  KM=K*A.transpose();rows.extend([[int(KM[i,j])for j in range(n)]for i in range(r)])
 KK,rr=nmod_mat(rows,p).rref();K=nmod_mat([[int(KK[i,j])for j in range(n)]for i in range(rr)],p)
 if rr==r:break
 r=rr
 print('OPERATOR_CLOSURE_RANK',step,r,flush=True)
assert r==3;kp=[next(j for j in range(n)if K[i,j])for i in range(r)];kf=[j for j in range(n)if j not in kp]
def qred(vec):
 v=list(vec)
 for i,j in enumerate(kp):
  c=v[j]
  for k in range(n):v[k]=(v[k]-c*int(K[i,k]))%p
 return [v[j]for j in kf]
MM=[]
for a in mm:
 co=[qred([int(a[i,j])for i in range(n)])for j in kf];MM.append(nmod_mat([[co[j][i]for j in range(12)]for i in range(12)],p))
assert all(MM[i]*MM[j]==MM[j]*MM[i]for i in range(8)for j in range(i));unit=nmod_mat([[a]for a in qred(red((0,)*8))],p)
@functools.cache
def mon(ex):
 if not any(ex):return unit
 j=next(i for i,e in enumerate(ex)if e);m=list(ex);m[j]-=1;return MM[j]*mon(tuple(m))
for jj,poly in enumerate(D['polynomials']):
 s=nmod_mat(12,1,p)
 for ex,pa,num,den in poly:
  c=int(num)*pow(int(den),-1,p)%p
  for k in range(3):c=c*pow(D['point'][k],pa[k],p)%p
  s=s+c*mon(tuple(ex[:8]))
 assert s==nmod_mat(12,1,p),jj
assert nmod_mat([[int(mon(basis[j])[i,0])for j in kf]for i in range(12)],p)==nmod_mat([[int(i==j)for j in range(12)]for i in range(12)],p)
rep={'scope':'GF discovery ONLY: closure of provisional15dim M4 operators gives12dim commuting cyclic quotient, all49 source polynomials annihilate unit','relation_rank':r,'quotient_free_indices':kf,'quotient_pivot_indices':kp,'quotient_matrices':[[[int(a[i,j])for j in range(12)]for i in range(12)]for a in MM],'quotient_unit':[int(unit[i,0])for i in range(12)],'quotient_basis_exponents':[list(basis[j])for j in kf],'seconds':time.monotonic()-st};Path('work/3958_Pzero_M4_closure.json').write_text(json.dumps(rep,indent=2)+'\n');print('GF_COMMUTING_CYCLIC_QUOTIENT12_ALL49_SOURCE_ANNIHILATION_PASS',time.monotonic()-st,flush=True)
