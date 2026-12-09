"""Fresh original t0 sources and all482 constant QQ pivots; no work cache."""

def fresh_residual_sources(root):
 """Fresh original QQ proof of allclosed xy=1 necessity and finite plane exception locus."""
 from pathlib import Path
 import json,gzip,hashlib,time,io,itertools,functools,struct,math
 from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly,nmod_mpoly_ctx,nmod_mat
 ROOT=Path(__file__).resolve().parents[1]
 SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_finite_necessity_exceptions'
 start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');newinp=json.loads(ip.read_text())
 for key in newinp['pinned_paths']:assert hashlib.sha256((ROOT/newinp[key]).read_bytes()).hexdigest()==newinp[key+'_sha256']
 inp=json.loads((ROOT/newinp['parent_input']).read_text())
 for key in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
 assert json.loads((ROOT/newinp['parent_certificate']).read_text())['status']=='PASS_UNCONDITIONAL_GENERIC_FIRST_I_T_ZERO_PLANE_CLASSIFICATION'
 st=time.monotonic();D=json.load(open(ROOT/inp['family_input']));Qd=json.load(open(ROOT/inp['quadric_input']));ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y'));V=list(ctx.gens()[:12]);x,y=ctx.gens()[-2:];zero=ctx.constant(0);one=ctx.constant(1);src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));sub=V+[x,y,zero];C=[[zero]*12 for _ in range(12)]
 for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
  q=sum((fmpq_mpoly(ss,src).compose(*sub)*V[k]for k,ss in enumerate(row)if ss!='0'),zero);C[i][j]=q;C[j][i]=-q
 @functools.cache
 def pf(ix):
  if not ix:return one
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 Q=[fmpq_mpoly(ss,src).compose(*sub)for ss in Qd['known_six_quadrics']+[v['quadric']for v in Qd['records']]+[Qd['reflected_quadric']]];P=pf(tuple(range(6)));L=[sum((fmpq_mpoly(ss,src).compose(*sub)*V[j]for j,ss in enumerate(row)),zero)for row in D['linear_rows']];pairs=list(itertools.combinations_with_replacement(range(12),2));pfsets=list(itertools.combinations(range(12),8));pc=fmpq_mpoly_ctx.get(('x','y'));f=io.BytesIO(gzip.decompress((ROOT/inp['source_export']).read_bytes()));r32=lambda:struct.unpack('<I',f.read(4))[0];magic,unused,ns,nt=[r32()for _ in range(4)];assert magic==0x41533451 and ns==826 and nt==3
 cols={}
 for jj in range(ns+nt):
  key,n=struct.unpack('<II',f.read(8));old={}
  for i in range(n):
   row,nn=struct.unpack('<QI',f.read(12));dd={}
   for k in range(nn):
    ex,a,b=struct.unpack('<IqQ',f.read(20));dd[(ex&255,(ex>>8)&255)]=fmpq(a,b)
   old[row]=pc.from_dict(dd)
  if key<1170:
   qi,mi=divmod(key,78);i,j=pairs[mi];q=Q[qi]*V[i]*V[j]
  elif key<1665:q=pf(pfsets[key-1170])
  else:q=P*L[key-1665]
  groups={}
  for ex,c in q.to_dict().items():
   row=sum(int(ex[j])<<(4*j)for j in range(12));groups.setdefault(row,{})[tuple(map(int,ex[12:]))]=c
  actual={r:pc.from_dict(dd)for r,dd in groups.items()};assert actual==old,('ORIGINAL_SOURCE_MISMATCH',key);cols[key]=actual
  if jj%150==0:print('FRESH_ORIGINAL_TZERO_QQ_SOURCE_MATCH',jj,key,time.monotonic()-st,flush=True)
 assert not f.read()
 Z=pc.constant(0);rows={}
 for j,col in cols.items():
  for row in col:rows.setdefault(row,set()).add(j)
 prime=inp['unit_discovery_prime'];steps=inp['expected_unit_pivots'];assert steps==482
 for step,(key,rk,expected)in enumerate(inp['unit_pivots']):
  pivot=cols.pop(key);q=pivot[rk];assert q.is_constant();co=q.to_dict()[(0,0)];assert co and int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)%prime==expected
  pivot={r:q/co for r,q in pivot.items()};others=list(rows[rk]-{key})
  for r in pivot:rows[r].remove(key)
  for j in others:
   col=cols[j];factor=col[rk]
   for r,q in pivot.items():
    value=col.get(r,Z)-factor*q
    if value:col[r]=value;rows[r].add(j)
    elif r in col:del col[r];rows[r].remove(j)
  if(step+1)%50==0:print('FRESH_PYTHON_QQ_UNIT_PREFIX',step+1,[len(cols[j])for j in [1665,1666,1667]],time.monotonic()-st,flush=True)
 assert all(len(cols[j])==167 for j in [1665,1666,1667]);print('PASS_ALL482_FRESH_QQ_UNIT_PIVOTS',time.monotonic()-st,flush=True)

 assert ROOT.resolve()==Path(root).resolve()
 return cols
