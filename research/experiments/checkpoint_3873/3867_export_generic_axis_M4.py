from pathlib import Path
import json,struct,math,time,gzip,itertools
s=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_all_closed_three_linear_necessities.py').read_text();s=s[:s.index('work=ROOT')];exec(compile(s,'exact_axis_descent_source','exec'));st=time.monotonic();nv=[4*q*u[5]-6*u[7],u[1],-8*q*u[5]+8*u[7]+6*u[9],u[3],u[4],u[5],u[6],u[7],u[8],u[9],(4*q+3)*u[5]-4*u[7]-2*u[9],u[11]];free=[1,3,4,5,6,7,8,9,11];qb=[f.compose(*nv,q)for f in F[:15]];fb=[descend(pf(ix))[0].compose(*nv,q)for ix in itertools.combinations(range(12),8)];PB=PP.compose(*nv,q);mon2=[u[i]*u[j]for ii,i in enumerate(free)for j in free[ii:]];source=[a*m for a in qb for m in mon2]+fb;assert len(source)==1170
monkeys=[];dummy=zero
for tup in itertools.combinations_with_replacement(free,4):
 exp=[0]*12
 for j in tup:exp[j]+=1
 key=sum(e<<(4*j)for j,e in enumerate(exp));monkeys.append(key);dummy+=nc.from_dict({tuple(exp)+(0,):1})
assert len(monkeys)==495
with Path('work/3867_generic_axis_M4_ZZ.bin').open('wb')as out:
 out.write(struct.pack('<IIII',0x4153345A,0,len(source),1))
 for key,poly in enumerate(source+[dummy]):
  dd=poly.to_dict();den=1
  for c in dd.values():den=math.lcm(den,int(c.denominator))
  groups={}
  for m,c in dd.items():
   vk=sum(int(m[j])<<(4*j)for j in range(12));ee=int(m[12]);co=int(c.numerator)*(den//int(c.denominator));assert abs(co)<2**63;groups.setdefault(vk,{})[ee]=co
  out.write(struct.pack('<II',key,len(groups)))
  for vk,co in groups.items():
   degree=max(co);out.write(struct.pack('<QI',vk,degree+1));out.write(struct.pack('<'+'q'*(degree+1),*[co.get(e,0)for e in range(degree+1)]))
report={'scope':'ConditionalonPROVEN3Lgenericaxis; degree4homrelationsQ15*45+all495Pf anddummyall495monomials forrowuniverse','source_count':len(source),'monomial_count':len(monkeys),'free_variable_indices':free,'all_monomial_keys':monkeys,'source_polynomials':list(map(str,source)),'P_polynomial':str(PB),'q_maxdegree':max(max((m[12]for m in p.to_dict()),default=0)for p in source),'seconds':time.monotonic()-st};Path('work/3867_generic_axis_M4_data.json.gz').write_bytes(gzip.compress(json.dumps(report,indent=2,default=int).encode(),mtime=0));print('GENERIC_AXIS_M4_EXPORTED',len(source),len(monkeys),report['q_maxdegree'],time.monotonic()-st,flush=True)
