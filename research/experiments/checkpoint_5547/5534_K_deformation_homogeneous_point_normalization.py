from pathlib import Path
exec(Path('work/5525_generic_K_deformation_point_model.py').read_text())
Qold=Q;Dsimple=(U*U-1)*(kk*kk-2)*(kk*kk-4*kk+2)/(2*kk*(kk-2)*(kk-1));ar=(kk-1+ii)/(kk-1-ii);assert Qold.square==ar*ar*Dsimple
Q=IteratedQuadraticAlgebra(F,Dsimple)
points0=[[Q(v.a)+Q.generator*Q(v.b*ar)for v in pt]for pt in points]
lin=[kk-1-ii,kk-1+ii];quad=(F.context.gens()[1]**2-2*F.context.gens()[1]+2)
def val(v,linear):
 if not v:return 1000000
 d=v.den;n=GaussianMultivariateFraction(F,v.real,v.imag,F.context.constant(1));out=0
 while not (rem:=divmod(d,quad)[1]):d=divmod(d,quad)[0];out-=1
 while True:
  q=n/linear
  if q.den.degrees()!=(0,0):break
  n=q;out+=1
  assert out<20
 return out
newpoints=[];records=[]
for ix,pt in enumerate(points0):
 shifts=[]
 for linear in lin:
  vv=min(val(v.a,linear)for v in pt);vv=min(vv,min(val(v.b,linear)for v in pt));shifts.append(vv)
  pt=[v*Q(linear**(-vv))for v in pt]
 newpoints.append(pt);records.append(shifts)
points=newpoints
for pt in points:
 for v in pt:
  assert divmod(v.a.den,quad)[1] and divmod(v.b.den,quad)[1]
print('PASS_HOMOGENEOUS_POINT_NORMALIZATION_AT_Z2',records,time.monotonic()-st,flush=True)
# Normalize nowhere to a selected coordinate; all subsequent finite filtration uses homogeneous vectors.
