from pathlib import Path
exec(Path('work/5595_triple_cubic_PL_modular_probe.py').read_text().split('mons=sorted')[0])
import struct,math
weights=[0,1,0,1,1,0,1,0,1,0,0,1];path=Path('work/5601_triple_tau_PL_source.bin');records=[]
with path.open('wb')as out:
 out.write(struct.pack('<IIII',0x4153345A,0,len(sources),len(targets)))
 for key,a in enumerate(sources+targets):
  items=[(ex[:12],int(ex[12])+sum(weights[j]*int(ex[j])for j in range(12)),c)for ex,c in a.to_dict().items()];par={b%2 for ex,b,c in items};assert len(par)==1;low=min(b for ex,b,c in items);rows={};denlcm=1
  for ex,b,c in items:denlcm=math.lcm(denlcm,int(c.denominator));rows.setdefault(ex,{})[(b-low)//2]=c
  out.write(struct.pack('<II',key,len(rows)))
  for ex,co in sorted(rows.items()):
   packed=sum(int(e)<<(4*j)for j,e in enumerate(ex));coeff=[int(co.get(j,0)*denlcm)for j in range(max(co)+1)];assert all(abs(c)<2**63 for c in coeff);out.write(struct.pack('<QI',packed,len(coeff)));out.write(struct.pack('<'+'q'*len(coeff),*coeff))
  records.append({'key':key,'T_power_removed':low,'rational_denominator':denlcm})
Path('work/5601_triple_tau_descent.json').write_text(json.dumps({'status':'EXACT_EVERY_COEFFICIENT_T_SIGN_DESCENT_T_UNIT_NOT_MEMBERSHIP_YET','V_T_weights':weights,'columns':records,'source_bytes':path.stat().st_size,'seconds':time.monotonic()-st},indent=2)+'\n');print('EXACT_TAU_PL_EXPORTED',path.stat().st_size,time.monotonic()-st)
