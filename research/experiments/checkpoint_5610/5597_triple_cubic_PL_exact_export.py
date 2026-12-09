from pathlib import Path
exec(Path('work/5595_triple_cubic_PL_modular_probe.py').read_text().split('mons=sorted')[0])
import struct,math
path=Path('work/5597_triple_PL_source.bin')
with path.open('wb')as out:
 out.write(struct.pack('<IIII',0x4153345A,0,len(sources),len(targets)))
 for key,a in enumerate(sources+targets):
  rows={};denlcm=1
  for ex,c in a.to_dict().items():denlcm=math.lcm(denlcm,int(c.denominator));rows.setdefault(ex[:12],{})[int(ex[12])]=c
  out.write(struct.pack('<II',key,len(rows)))
  for ex,co in sorted(rows.items()):
   packed=sum(int(e)<<(4*j)for j,e in enumerate(ex));coeff=[int(co.get(j,0)*denlcm)for j in range(max(co)+1)];assert all(abs(c)<2**63 for c in coeff);out.write(struct.pack('<QI',packed,len(coeff)));out.write(struct.pack('<'+'q'*len(coeff),*coeff))
print('EXACT_PL_EXPORTED',path.stat().st_size,time.monotonic()-st)
