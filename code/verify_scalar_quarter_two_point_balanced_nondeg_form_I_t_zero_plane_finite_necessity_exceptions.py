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

# y=1/x; all removed factors are units on this curve.
uc=fmpq_mpoly_ctx.get(('s','q','u'));xc=uc.gens()[0];uZ=uc.constant(0);converted={};scalings=[]
for key,col in cols.items():
 dd={}
 for row,poly in col.items():
  co={}
  for (ex,ey),c in poly.to_dict().items():
   e=int(ex)-int(ey);co[e]=co.get(e,fmpq(0))+c
  co={e:c for e,c in co.items()if c}
  if co:dd[row]=co
 shift=min((e for co in dd.values()for e in co),default=0);lcm=math.lcm(*(int(c.denominator)for co in dd.values()for c in co.values()))
 converted[key]={row:uc.from_dict({(e-shift,0,0):c*lcm for e,c in co.items()})for row,co in dd.items()};scalings.append({'source_key':key,'removed_x_power':shift,'integer_multiplier':lcm})

rows=set(r for col in converted.values()for r in col);assert len(rows)==newinp['expected_residual_rows']==167
lit=json.loads(gzip.decompress((ROOT/newinp['literal_data']).read_bytes()));basis=lit['source_basis_keys'];assert len(basis)==73 and lit['target_keys']==[1665,1666,1667]
assert len(set(basis))==73 and all(key in converted and key<1665 for key in basis)
newDs=[]
for rec in lit['records']:
 den=fmpq_mpoly(rec['common_denominator'],uc);assert den and list(map(int,den.degrees()))==[12,0,0]
 nums=[fmpq_mpoly(q,uc)for q in rec['cleared_residual_source_numerators']];assert len(nums)==73
 acc={row:-den*converted[rec['target_key']].get(row,uZ)for row in rows}
 for key,mul in zip(basis,nums):
  for row,q in converted[key].items():acc[row]+=mul*q
 assert all(not q for q in acc.values()),'ORIGINAL_XY_ONE_ALLROW_IDENTITY_REJECTED'
 newDs.append(den);print('PASS_FRESH_ALL167_XY_ONE_QQ_ROWS',rec['target_key'],time.monotonic()-start,flush=True)
assert newDs[0]==newDs[1]==newDs[2]
bez=json.loads((ROOT/newinp['bezout_data']).read_text());decode=lambda ss:fmpq_poly([fmpq(c)for c in ss]);dd=decode(bez['D_coefficients']);rr=decode(bez['reciprocal_coefficients']);aa=decode(bez['A_coefficients']);bb=decode(bez['B_coefficients'])
assert dd.degree()==12 and dd[0] and rr==fmpq_poly(list(reversed(dd.coeffs()))) and aa*dd+bb*rr==1
assert newDs[0]==uc.from_dict({(j,0,0):c for j,c in enumerate(dd.coeffs())if c})
print('PASS_LITERAL_RECIPROCAL_BEZOUT_ALL_NONZERO_CLOSED_X',time.monotonic()-start,flush=True)
# Recheck reflection on the original full t=0 Pfaffian and three linear forms.
J=json.loads((ROOT/newinp['reflection_input']).read_text());jv=[sum((fmpq_mpoly(ss,src).compose(*sub)*v for ss,v in zip(row,V)),zero)for row in J['reflection_T']]
assert P.compose(*jv,y,x)==P
A=[[zero,zero,one*2],[-x/3,-one,-2*y/3],[one/2,zero,zero]]
for i in range(3):assert L[i].compose(*jv,y,x)==sum((A[i][j]*L[j]for j in range(3)),zero)
assert A[0][2]*(-A[1][1]*A[2][0])==one
print('PASS_ORIGINAL_P_AND_FULL_THREE_L_REFLECTION',time.monotonic()-start,flush=True)
# The old plane identities give an explicit finite remaining locus after reflection.
oldlit=json.loads(gzip.decompress((ROOT/inp['literal_data']).read_bytes()));H=fmpq_mpoly(newinp['plane_factor_H'],pc);xx,yy=pc.gens();base=xx**3*yy**3*(xx*yy-1)*H
assert list(map(int,H.degrees()))==[48,44] and len(H)==561
for rec in oldlit['records']:
 d=fmpq_mpoly(rec['common_denominator'],pc);assert d*base.leading_coefficient()==base*d.leading_coefficient()
assert H.gcd(H.compose(yy,xx)).is_constant()
report={'status':'PASS_ALL_CLOSED_XY_ONE_THREE_LINEAR_NECESSITY_AND_FINITE_PLANE_EXCEPTIONS','scope':newinp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_QQ_sources_rebuilt':826,'exact_constant_pivots':482,'residual_basis':73,'literal_targets':3,'all_rows_per_target':167,'curve_denominator_degree':12,'reciprocal_Bezout_literal_verified':True,'P_and_full_L_reflection_verified':True,'plane_H_bidegree':[48,44],'plane_H_terms':561,'H_and_reflection_coprime':True,'finite_remaining_set':'H(x,y)=H(y,x)=0, xy(xy-1)!=0','allclosed_plane_AS_sufficiency_or_exhaustion_proved':False,'full_AS4_classification_complete':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
