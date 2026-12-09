from pathlib import Path
exec(Path('work/5504_reparametrized_K_deformation_model.py').read_text().split("out={'status'")[0])
oldF,oldK,oldCC=F,K,CC;oldX,oldY,oldT=X,Y,T;oldzero,oldone=oldF.zero,oldF.one;ii=oldF(oldK(S.I));L=[[]for _ in range(16)]
for n,entries in enumerate([[(1,oldone/2),(4,oldone/2)],[(3,oldone/2),(12,oldone/2)],[(7,oldone/2),(13,oldone/2),(0,-oldone)],[(11,oldone/2),(14,oldone/2)],[(15,oldone),(2,-oldone/2),(8,-oldone/2)],[(5,oldone),(10,oldone),(0,oldX),(2,oldY/2),(8,oldY/2),(6,oldT/2),(9,oldT/2)]]):
 for at,co in entries:L[at].append((n,co))
for n,(a,b)in enumerate(itertools.combinations(range(4),2)):L[4*a+b].append((n+6,ii));L[4*b+a].append((n+6,-ii))
Rold=[[sum((co*oldCC[j][col]for j,co in L[row]),oldzero)for col in range(6)]for row in range(16)]
ks=S.Symbol('k');B=GaussianMultivariateFunctionField(ks);G=IteratedQuadraticAlgebra(B,2);ep=G.generator;k=G(B(ks));zz=k+2/k;rad=G(B(S.I))*(k-2/k);uu=(32*(zz-3)**2-(zz-2)**4+8*(zz-3)*(zz-4)*rad)/(zz-2)**4
assert(zz-2)**4*(uu+1)**2-64*uu*(zz-3)**2==G.zero
@functools.cache
def mono(u_exp,z_exp):return uu**u_exp*zz**z_exp
@functools.cache
def rational(co):return G(B(S.Rational(int(co.numerator),int(co.denominator))))
def scale_leaf(v,shift):
 if not v:return G.zero
 de={int(ex[0])for ex in v.den.monoms()};assert len(de)==1;d=next(iter(de));den=sum((rational(co)*zz**int(ex[1])for ex,co in v.den.to_dict().items()),G.zero)
 def num(poly):
  out=G.zero
  for ex,co in poly.to_dict().items():
   hh=int(ex[0])+shift-d;assert hh%3==0;out+=rational(co)*mono(hh//3,int(ex[1]))
  return out
 return(num(v.real)+G(B(S.I))*num(v.imag))/den
def convert(v,shift):return scale_leaf(v.a,shift)+ep*scale_leaf(v.b,shift)
gw=[0,5,2,1];fw=[5,1,0,3,2,4];R=[]
for row in range(16):
 a,b=divmod(row,4);R.append([convert(Rold[row][j],3-fw[j]-gw[a]-gw[b])for j in range(6)])
print('EXACT_SCALED_R_ON_DISCRIMINANT_READY',time.monotonic()-st,flush=True)
rows=[]
for j in range(6):
 for a in range(4):
  left=[G.zero]*64;right=[G.zero]*64
  for word in range(16):left[16*a+word]=R[word][j];right[4*word+a]=R[word][j]
  rows.extend([left,right])
p=1009;im=int(S.sqrt_mod(-1,p,all_roots=True)[0]);rm=int(S.sqrt_mod(2,p,all_roots=True)[0])
def ratp(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
def leaf(v,at):return(sum(ratp(c)*pow(at,int(ex[0]),p)for ex,c in v.real.to_dict().items())+im*sum(ratp(c)*pow(at,int(ex[0]),p)for ex,c in v.imag.to_dict().items()))*pow(sum(ratp(c)*pow(at,int(ex[0]),p)for ex,c in v.den.to_dict().items())%p,-1,p)%p
def sample(v,at):return(leaf(v.a,at)+rm*leaf(v.b,at))%p
def rank(a):
 a=[r[:]for r in a];rr=0;pivs=[];selected=list(range(len(a)))
 for col in range(64):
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
for at in range(3,10):
 try:
  mat=[[sample(v,at)for v in row]for row in rows];rr,pp,ii=rank(mat);reports.append({'k':at,'rank':rr,'A3_dimension':64-rr,'pivot_columns':pp,'selected_rows':ii});print('MODULAR_A3',at,rr,64-rr,time.monotonic()-st,flush=True)
 except(ValueError,ZeroDivisionError):continue
Path('work/5507_K_deformation_discriminant_A3_probe.json').write_text(json.dumps({'status':'DISCOVERY_ONLY_FINITE_FIELD_A3_RANKS','prime':p,'imag_root':im,'sqrt2_root':rm,'samples':reports,'seconds':time.monotonic()-st},indent=2)+'\n')
