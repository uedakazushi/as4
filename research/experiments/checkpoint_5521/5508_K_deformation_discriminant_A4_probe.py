from pathlib import Path
exec(Path('work/5507_K_deformation_discriminant_A3_probe.py').read_text().split('reports=[]')[0])
def rank4(a):
 a=[r[:]for r in a];rr=0;pivs=[];selected=list(range(len(a)))
 for col in range(256):
  hit=next((j for j in range(rr,len(a))if a[j][col]),None)
  if hit is None:continue
  a[rr],a[hit]=a[hit],a[rr];selected[rr],selected[hit]=selected[hit],selected[rr];iv=pow(a[rr][col],-1,p);a[rr]=[v*iv%p for v in a[rr]]
  for j in range(rr+1,len(a)):
   co=a[j][col]
   if co:a[j]=[(x-co*y)%p for x,y in zip(a[j],a[rr])]
  pivs.append(col);rr+=1
  if rr==len(a):break
 return rr,pivs,selected[:rr]
reports=[]
for at in range(3,7):
 try:
  rs=[[sample(v,at)for v in row]for row in R];mat=[]
  for j in range(6):
   for w in range(16):
    left=[0]*256;right=[0]*256
    for ab in range(16):left[16*w+ab]=rs[ab][j];right[16*ab+w]=rs[ab][j]
    mat.extend([left,right])
   for a in range(4):
    for b in range(4):
     mid=[0]*256
     for ab in range(16):mid[64*a+4*ab+b]=rs[ab][j]
     mat.append(mid)
  rr,pp,ii=rank4(mat);reports.append({'k':at,'rank':rr,'A4_dimension':256-rr,'pivot_columns':pp,'selected_rows':ii});print('MODULAR_A4',at,rr,256-rr,time.monotonic()-st,flush=True)
 except(ValueError,ZeroDivisionError):continue
Path('work/5508_K_deformation_discriminant_A4_probe.json').write_text(json.dumps({'status':'DISCOVERY_ONLY_FINITE_FIELD_A4_RANKS','prime':p,'samples':reports,'seconds':time.monotonic()-st},indent=2)+'\n')
