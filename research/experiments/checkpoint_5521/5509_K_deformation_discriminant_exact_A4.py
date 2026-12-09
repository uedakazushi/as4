from pathlib import Path
exec(Path('work/5507_K_deformation_discriminant_A3_probe.py').read_text().split('reports=[]')[0])
def ech(mat,n,label):
 basis=[];pivs=[]
 for ix,row in enumerate(mat):
  row=row[:]
  for pp,rr in zip(pivs,basis):
   c=row[pp]
   if c:
    for j in range(pp,n):
     if rr[j]:row[j]-=c*rr[j]
  pp=next((j for j,c in enumerate(row)if c),None)
  if pp is not None:
   inv=1/row[pp];row=[c*inv if c else G.zero for c in row];basis.append(row);pivs.append(pp)
  print(label,ix+1,'rank',len(pivs),'seconds',time.monotonic()-st,flush=True)
 return basis,pivs
es,ps=ech(rows,64,'A3');assert len(ps)==44
free=[j for j in range(64)if j not in ps];maps=[[G.zero]*20 for j in range(64)]
for a,j in enumerate(free):maps[j][a]=G.one
for row,pp in reversed(list(zip(es,ps))):
 for j in range(pp+1,64):
  if row[j]:
   for a in range(20):
    if maps[j][a]:maps[pp][a]-=row[j]*maps[j][a]
assert all(not sum((row[j]*maps[j][a]for j in range(64)if row[j]),G.zero)for row in rows for a in range(20))
mat=[]
for w in range(16):
 for col in range(6):
  rr=[G.zero]*80
  for ab in range(16):
   v=R[ab][col]
   if v:
    first3=4*w+ab//4;last=ab%4
    for a in range(20):
     if maps[first3][a]:rr[4*a+last]+=v*maps[first3][a]
  mat.append(rr)
bs,pp=ech(mat,80,'A4');assert len(pp)==43
print('PASS_EXACT_CHARACTERISTIC_ZERO_A3_20_A4_37',time.monotonic()-st,flush=True)
Path('work/5509_K_deformation_discriminant_exact_A4.json').write_text(json.dumps({'status':'PASS_EXACT_CHAR0_A3_20_A4_37','field':'QQ(i)(k)[epsilon]/(epsilon²-2)','A3_rank':len(ps),'A3_free_words':free,'A4_reduced_relation_rank':len(pp),'A4_dimension':80-len(pp),'A3_pivots':ps,'A4_pivots':pp,'seconds':time.monotonic()-st},indent=2)+'\n')
