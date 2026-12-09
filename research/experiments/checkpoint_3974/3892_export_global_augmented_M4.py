from pathlib import Path
import struct,json,gzip,time
s=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_four_necessary_quadrics.py').read_text();s=s[:s.index('P=pf')];exec(compile(s,'fresh_global_original_N','exec'));st=time.monotonic();D=model;Qd=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());Q=[fmpq_mpoly(s,ctx)for s in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]];source=[a*v[i]*v[j]for a in Q for i in range(12)for j in range(i,12)]+[pf(ix)for ix in itertools.combinations(range(12),8)];P=pf(tuple(range(6)));L=[sum((fmpq_mpoly(co,ctx)*v[j]for j,co in enumerate(row)),zero)for row in D['linear_rows']];targets=[P*l for l in L];assert len(source)==1665;prime=998244353
for exact in[False,True]:
 path=Path('work/3892_global_augmented_M4_'+('QQ'if exact else'GF')+'.bin')
 with path.open('wb')as f:
  f.write(struct.pack('<IIII',0x41533451 if exact else 0x4153344D,0 if exact else prime,len(source),3))
  for key,poly in enumerate(source+targets):
   groups={}
   for m,c in poly.to_dict().items():
    vk=sum(int(m[j])<<(4*j)for j in range(12));e=sum(int(m[12+j])<<(8*j)for j in range(3));a,b=int(c.numerator),int(c.denominator);assert abs(a)<2**63 and b<2**64;groups.setdefault(vk,[]).append((e,a,b))
   f.write(struct.pack('<II',key,len(groups)))
   for key,terms in groups.items():
    f.write(struct.pack('<QI',key,len(terms)))
    for e,a,b in terms:f.write(struct.pack('<IqQ',e,a,b)if exact else struct.pack('<II',e,a*pow(b,-1,prime)%prime))
 print('EXPORTED_GLOBAL_AUGMENTED_M4',str(path),path.stat().st_size,time.monotonic()-st,flush=True)
Path('work/3892_global_augmented_M4_data.json.gz').write_bytes(gzip.compress(json.dumps({'scope':'GlobalQQ[x,y,t] originalPf495+15knownnecessaryQ*78; targetsP*L0,P*L1,P*L2. NoLassumptions.','source':list(map(str,source)),'targets':list(map(str,targets)),'seconds':time.monotonic()-st}).encode(),mtime=0))
