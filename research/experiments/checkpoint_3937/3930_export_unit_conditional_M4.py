from pathlib import Path
import json,itertools,functools,struct,time,math,gzip
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();D=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());Qd=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));g=ctx.gens();v=g[:12];x,y,t=g[12:];zero=ctx.constant(0);one=ctx.constant(1);delta=x*y-t*t+one;free=[0,1,3,4,5,6,8,9,11];co=[[fmpq_mpoly(c,ctx)for c in row]for row in D['linear_rows']];sub=[v[j]if j in free else zero for j in range(12)];rest=sum((co[0][j]*v[j]for j in free if j!=0),zero);sub[7]=-(delta*v[0]+rest)/4;sub[0]=v[0]-2*sub[7];sub[2]=-fmpq(3,2)*sum((co[1][j]*sub[j]for j in range(12)if j!=2),zero);sub[10]=-sum((co[2][j]*sub[j]for j in range(12)if j!=10),zero)
assert sub[0]+2*sub[7]==v[0]
assert all(not sum((c*vv for c,vv in zip(row,sub)),zero)for row in co)
Path('work/3930_global_unit_linear_substitution.json').write_text(json.dumps({'scope':'All closed parameters: polynomial isomorphism from nine coordinates to kernel of threeL; NO necessity assertion','free_variable_labels':['w0','v1','v3','v4','v5','v6','v8','v9','v11'],'free_indices':free,'inverse_w0':'v0+2*v7','substitution':list(map(str,sub)),'parameter_degrees':[max((sum(m[12:])for m in p.to_dict()),default=0)for p in sub]},indent=2,default=int)+'\n')
print('ALL_CLOSED_UNIT_LINEAR_TRIVIALIZATION_VERIFIED',time.monotonic()-st,flush=True)
def strip(p):
 n=0
 while p:
  a,b=divmod(p,delta)
  if b:break
  p=a;n+=1
 return p,n
C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 q=sum((fmpq_mpoly(c,ctx)*sub[k]for k,c in enumerate(row)if c!='0'),zero);C[i][j]=q;C[j][i]=-q
scaled_rows=[]
for i in range(12):
 if all(not z or not divmod(z,delta)[1]for z in C[i]):
  for j in range(12):
   if j!=i:C[i][j]=C[i][j]//delta;C[j][i]=-C[i][j]
  scaled_rows.append(i)
print('CONDITIONAL_POLYNOMIAL_SUBSTITUTION',time.monotonic()-st,'delta_scaled_C_rows',scaled_rows,flush=True)
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
Q=[];qstrips=[]
for ss in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]:
 z,n=strip(fmpq_mpoly(ss,ctx).compose(*sub,x,y,t));Q.append(z);qstrips.append(n)
print('CONDITIONAL_QUADRICS_READY',qstrips,time.monotonic()-st,flush=True);source=[z*v[i]*v[j]for z in Q for ii,i in enumerate(free)for j in free[ii:]];pfstrips=[]
for i,ix in enumerate(itertools.combinations(range(12),8)):
 z,n=strip(pf(ix));source.append(z);pfstrips.append(n)
 if i%50==0:print('CONDITIONAL_PFAFFIANS',i,'terms',len(z),'paramdegree',max((sum(m[12:])for m in z.to_dict()),default=0),time.monotonic()-st,flush=True)
assert len(source)==1170;P=pf(tuple(range(6)));monkeys=[];dummy=zero
for tup in itertools.combinations_with_replacement(free,4):
 ee=[0]*12
 for j in tup:ee[j]+=1
 monkeys.append(sum(e<<(4*j)for j,e in enumerate(ee)));dummy+=ctx.from_dict({tuple(ee)+(0,0,0):1})
targets=[v[11]**4,dummy];prime=998244353
for exact in[False,True]:
 path=Path('work/3930_conditional_global_M4_'+('ZZ'if exact else'GF')+'.bin')
 with path.open('wb')as out:
  out.write(struct.pack('<IIII',0x4153344A if exact else 0x4153344D,0 if exact else prime,1170,2))
  for key,z in enumerate(source+targets):
   dd=z.to_dict();den=1
   for c in dd.values():den=math.lcm(den,int(c.denominator))
   groups={}
   for m,c in dd.items():
    vk=sum(int(m[j])<<(4*j)for j in range(12));ee=sum(int(m[12+j])<<(8*j)for j in range(3));a,b=int(c.numerator),int(c.denominator);groups.setdefault(vk,[]).append((ee,a,b))
   out.write(struct.pack('<II',key,len(groups)))
   for vk,cs in groups.items():
    out.write(struct.pack('<QI',vk,len(cs)))
    for e,a,b in cs:
     zz=a*(den//b);assert abs(zz)<2**63;out.write(struct.pack('<Iq',e,zz)if exact else struct.pack('<II',e,a*pow(b,-1,prime)%prime))
 print('EXPORTED_CONDITIONAL_GLOBAL_M4',str(path),path.stat().st_size,time.monotonic()-st,flush=True)
report={'scope':'THREE_L_ASSUMED generic3parameter, polynomial delta-scaled substitution and congruence; no unconditional necessity','free_variables':free,'delta':str(delta),'substitution':list(map(str,sub)),'congruence_delta_scaled_rows':scaled_rows,'Q_delta_factors_removed':qstrips,'Pf_delta_factors_removed':pfstrips,'source':list(map(str,source)),'P':str(P),'all_monomial_keys':monkeys,'seconds':time.monotonic()-st};Path('work/3930_conditional_global_data.json.gz').write_bytes(gzip.compress(json.dumps(report).encode(),mtime=0));print('CONDITIONAL_GLOBAL_DATA_COMPLETE',time.monotonic()-st,flush=True)
