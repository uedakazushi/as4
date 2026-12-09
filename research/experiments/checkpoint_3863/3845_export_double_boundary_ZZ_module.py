from pathlib import Path
import struct,json,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly
s=Path('work/3636_firstI_x_axis_exact_CAS.py').read_text();s=s[:s.index('for boundary,budget')];exec(compile(s,'original_axis_boundary_QQ_polynomials','exec'));st=time.monotonic();nv=[z if j in[4,11]else v[j]for j in range(12)];Qb=[q.compose(*nv,x)for q in qs];Fb=[pf(ix).compose(*nv,x)for ix in itertools.combinations(range(12),8)];Pb=P.compose(*nv,x);remain=[j for j in range(12)if j not in[4,11]];mon2=[v[i]*v[j]for i in remain for j in remain if i<=j];allsource=[q*m for q in Qb for m in mon2]+Fb;source=[(i,q)for i,q in enumerate(allsource)if q];targets=[(1320+j,Pb*v[j])for j in remain];entries=0;terms=0
with Path('work/3845_double_boundary_ZZ.bin').open('wb')as out:
 out.write(struct.pack('<IIII',0x4153345A,0,len(source),len(targets)))
 for key,q in source+targets:
  dd=q.to_dict();den=1
  for c in dd.values():den=math.lcm(den,int(c.denominator))
  groups={}
  for m,c in dd.items():
   vk=sum(int(m[j])<<(4*j)for j in range(12));e=int(m[12]);num=int(c.numerator)*(den//int(c.denominator));assert abs(num)<2**63;groups.setdefault(vk,{})[e]=num
  out.write(struct.pack('<II',key,len(groups)))
  for vk,co in groups.items():
   d=max(co);out.write(struct.pack('<QI',vk,d+1));out.write(struct.pack('<'+'q'*(d+1),*[co.get(e,0)for e in range(d+1)]));entries+=1;terms+=len(co)
report={'scope':'Original15necessaryQ*all55V²+all495Pf, v4=v11=0; targetsP*V10; exactQQconstantdenominatorsclearedonly; noLassumed','original_source_count':len(allsource),'nonzero_source_count':len(source),'target_count':len(targets),'entries':entries,'terms':terms,'seconds':time.monotonic()-st};Path('work/3845_double_boundary_export.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
