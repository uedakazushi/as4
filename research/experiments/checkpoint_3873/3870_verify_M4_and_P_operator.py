from pathlib import Path
exec(Path('work/3869_recover_M4_coordinates.py').read_text().split("f=Path('work/3868")[0])
from flint import fmpq_mpoly
D=json.loads(gzip.decompress(Path('work/3867_generic_axis_M4_data.json.gz').read_bytes()));R=json.loads(gzip.decompress(Path('work/3869_generic_axis_M4_coordinates.json.gz').read_bytes()))
coords={int(k):{int(j):GaussianMultivariateFraction(K,fmpq_mpoly(c[0],ctx),K.polynomial_zero,fmpq_mpoly(c[1],ctx))for j,c in d.items()}for k,d in R['coordinates'].items()};free=R['free_monomial_keys'];assert len(free)==24
for j,k in enumerate(free):assert coords[k]=={j:K.one}
mc=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(12))+('q',))
def terms(poly):
 dd={}
 for m,c in poly.to_dict().items():
  key=sum(int(m[j])<<(4*j)for j in range(12));e=(int(m[12]),);dd.setdefault(key,{})[e]=c
 return {k:lift(ctx.from_dict(d))for k,d in dd.items()}
def combine(dd):
 out={}
 for k,c in dd.items():
  for j,a in coords[k].items():out[j]=out.get(j,K.zero)+c*a
 return {j:a for j,a in out.items()if a}
for n,s in enumerate(D['source_polynomials']):
 assert not combine(terms(fmpq_mpoly(s,mc))),n
 if n%100==0:print('QQ_SOURCE_KERNEL',n,time.monotonic()-st,flush=True)
print('ALL1170_EXACT_SOURCE_KERNELS_PASS',time.monotonic()-st,flush=True)
unit=1<<44
mat={j:[coords[k-unit+(1<<(4*j))]for k in free]for j in D['free_variable_indices']if j!=11}
def mv(M,v):
 out={}
 for k,c in v.items():
  for j,a in M[k].items():out[j]=out.get(j,K.zero)+c*a
 return {j:a for j,a in out.items()if a}
pd=terms(fmpq_mpoly(D['P_polynomial'],mc));PM=[]
for col in range(24):
 out={}
 for key,c in pd.items():
  vv={col:c}
  for j in mat:
   for _ in range((key>>(4*j))&15):vv=mv(mat[j],vv)
  for j,a in vv.items():out[j]=out.get(j,K.zero)+a
 PM.append({j:a for j,a in out.items()if a})
 print('P_OPERATOR_COLUMN',col,time.monotonic()-st,flush=True)
def rank(M):
 piv={}
 for col in M:
  d=col.copy()
  while d:
   r=min(d)
   if r not in piv:
    a=d[r];piv[r]={j:c/a for j,c in d.items()};break
   a=d[r]
   for j,c in piv[r].items():
    z=d.get(j,K.zero)-a*c
    if z:d[j]=z
    else:d.pop(j,None)
 return len(piv)
rr=rank(PM);print('EXACT_P_RANK',rr,time.monotonic()-st,flush=True)
power=PM;records=[rr]
for n in range(2,6):
 if records[-1]<=12:break
 power=[mv(PM,c)for c in power];records.append(rank(power));print('EXACT_P_POWER_RANK',n,records[-1],time.monotonic()-st,flush=True)
def pack(c):return [str(c.real),str(c.den)]
report={'exact_source_kernel_count':1170,'free_basis_count':24,'all_basis_v11_divisible':True,'P_operator':[{str(j):pack(c)for j,c in col.items()}for col in PM],'P_power_ranks':records,'seconds':time.monotonic()-st,'scope':'Discovery exact QQ(q)kernel and P action; rank-lower certificate and independent final replay still required'}
Path('work/3870_generic_axis_P_operator.json.gz').write_bytes(gzip.compress(json.dumps(report).encode(),mtime=0))
print('EXACT_M4_P_OPERATOR_DONE',records,time.monotonic()-st,flush=True)
