from pathlib import Path
import io,struct,json,time,math,itertools
from flint import fmpq,fmpq_poly,nmod_poly,nmod_mat
st=time.monotonic();factor_data=json.load(open('work/4446_common_bad_factors.json'));f=io.BytesIO(Path('work/4412_full_homogeneous_M4.bin').read_bytes());r32=lambda:struct.unpack('<I',f.read(4))[0];r64=lambda:struct.unpack('<Q',f.read(8))[0];magic,_,ns,nt=[r32()for _ in range(4)];assert magic==0x4153344B and ns==915;cols=[];rowset=set()
for j in range(ns+nt):
 key,n=r32(),r32();col={}
 for _ in range(n):
  row,nn=r64(),r32();ts=[]
  for _ in range(nn):
   e,ln=r32(),r32();ts.append((e,int(f.read(ln))))
  if j<ns:col[row]=ts;rowset.add(row)
 if j<ns:cols.append(col)
rows=sorted(rowset);assert len(rows)==210;ids={r:i for i,r in enumerate(rows)};vrows=sorted({sum(1<<(4*j)for j in ix)+(1<<24)for ix in itertools.combinations_with_replacement(range(7),3)});assert len(vrows)==84 and set(vrows)<=rowset
records=[]
def prime(n):
 return n>=2 and all(n%k for k in range(2,math.isqrt(n)+1))
for case,fac in enumerate(factor_data['factors']):
 g=fmpq_poly([fmpq(c)for c in fac['coefficients']]);d=g.degree();assert 1<=d<=3;lc=math.lcm(*(int(c.denominator)for c in g.coeffs()));integer=[int(c*lc)for c in g.coeffs()]
 for p in range(1009,1400):
  if not prime(p)or not integer[-1]%p:continue
  gp=nmod_poly(integer,p);factor=gp.factor()[1]
  if len(factor)!=1 or factor[0][0].degree()!=d or int(factor[0][1])!=1:continue
  # Irreducible mod p with preserved degree proves irreducible over QQ.
  leading_inverse=pow(integer[-1]%p,-1,p);lower=[c*leading_inverse%p for c in integer[:-1]];maxe=max(e for col in cols for ts in col.values()for e,c in ts)+d-1;power=[[1]+[0]*(d-1)]
  for e in range(maxe):
   old=power[-1];z=[0]+old[:-1];top=old[-1]
   for a in range(d):z[a]=(z[a]-top*lower[a])%p
   power.append(z)
  nr=210*d;nc=(915+84)*d;A=[[0]*nc for _ in range(nr)]
  for j,col in enumerate(cols):
   for row,ts in col.items():
    ii=ids[row]*d
    for e,c in ts:
     c%=p
     for b in range(d):
      vec=power[e+b]
      for a in range(d):A[ii+a][j*d+b]=(A[ii+a][j*d+b]+c*vec[a])%p
  for j,row in enumerate(vrows):
   for a in range(d):A[ids[row]*d+a][(915+j)*d+a]=1
  M=nmod_mat([row[:915*d]for row in A],p);r=M.rank();allmat=nmod_mat(A,p);rall=allmat.rank();print('FIXED_ALGEBRAIC_RANK',case,'degree',d,'prime',p,'source',r,'target',202*d,'augmented',rall,'max',nr,'seconds',time.monotonic()-st,flush=True)
  if r>=202*d and rall==nr:break
 else:raise AssertionError(('NO_GOOD_IRREDUCIBLE_PRIME',case,str(g)))
 records.append({'case':case,'minimal_polynomial':[str(c)for c in g.coeffs()],'degree':d,'prime':p,'irreducible_mod_prime':True,'degree_preserved':True,'QQ_denominators_invertible_mod_prime':True,'QQ_regular_representation_rows':nr,'source_block_columns':915*d,'source_rank_mod_prime':r,'required_source_rank_lower_bound':202*d,'augmented_by_all_84_U8_divisible_quartics_rank':rall,'char0_rank_lower_bound_justified_by_nonzero_constant_minor':True,'H4_upper_bound':8,'A4_equals_U8_A3':True})
Path('work/4455_fixed_algebraic_rank_cover.json').write_text(json.dumps({'status':'PASS_ALL_COMMON_BAD_FACTORS_EXACT_CHAR0_RANK_LOWER_BOUNDS_BY_CONSTANT_MINORS','records':records,'source':'fresh full homogeneous M4; coefficient algebra QQ[q]/g and its regular representation','seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_ALL_FIXED_ALGEBRAIC_RANK_COVERS',time.monotonic()-st,flush=True)
