from pathlib import Path
exec(Path('work/5507_K_deformation_discriminant_A3_probe.py').read_text().split('reports=[]')[0])
for j in range(6):
 print('COL',j,[(divmod(w,4),('both'if v.a and v.b else 'a'if v.a else 'b')) for w in range(16)if(v:=R[w][j])],flush=True)
for mask in itertools.product(range(2),repeat=4):
 good=True;cs=[]
 for j in range(6):
  ss={(int(bool(R[w][j].b))+mask[w//4]+mask[w%4])%2 for w in range(16)if R[w][j]}
  if len(ss)!=1:good=False;break
  cs.append(next(iter(ss)))
 if good:print('PURE_EPSILON_PARITY',mask,cs,flush=True)
