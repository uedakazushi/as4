from pathlib import Path
import json,time
from flint import fmpq,fmpq_poly
src=Path('work/4042_t_axis_filtration_norm_inventory.py').read_text();exec(compile(src[:src.index('polys={}')],'exact_setup_for_factor_origins','exec'));st=time.monotonic();factor=fmpq_poly([1,0,0,0,7,0,0,0,1]);hits=[]
def up(poly):
 dd=poly.to_dict();return fmpq_poly([dd.get((j,),fmpq(0))for j in range(int(poly.degrees()[0])+1)])if poly else fmpq_poly([])
def div(poly):return bool(poly)and not(up(poly)%factor)
def coeffs(c):
 if isinstance(c,NativeQuadraticFraction):return coeffs(c.a)+coeffs(c.b)
 return[c]
def regular(c,label):
 for j,b in enumerate(coeffs(c)):
  if div(b.den):hits.append(label+':den_component'+str(j))
def norm(c,label):
 while isinstance(c,NativeQuadraticFraction):c=c.norm()
 if div(c.real*c.real+c.imag*c.imag):hits.append(label+':norm_numerator')
 regular(c,label)
for j,val in enumerate(V):regular(val,'V'+str(j))
for name,mat in [('C',C),('frame',frame),('R',R)]:
 for i,row in enumerate(mat):
  for j,val in enumerate(row):regular(val,name+str(i)+','+str(j))
for key in ['ell0','ell1','b','c']:regular(dec4(aux[key]),'point_aux_'+key)
bq,cq=dec4(aux['b']),dec4(aux['c']);norm(bq*bq-4*cq,'point_quadratic_discriminant')
for i,row in enumerate(lit['points']):
 for j,(a,b)in enumerate(row):regular(dec4(a),'point'+str(i)+','+str(j)+'a');regular(dec4(b),'point'+str(i)+','+str(j)+'b')
for j,n in enumerate(lit['pivot_norms']):norm(dec4(n),'pivot'+str(j))
rep={'scope':'Exact factor origin tracing only','n_factor':'n8+7n4+1','u_factor':'u2-4u+9','hits':hits,'seconds':time.monotonic()-st};Path('work/4081_filtration_exclusion_origins.json').write_text(json.dumps(rep,indent=2)+'\n');print(rep)
