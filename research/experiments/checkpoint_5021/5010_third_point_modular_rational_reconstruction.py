from pathlib import Path
import json,sys,time
from flint import nmod_poly
st=time.monotonic();source=sys.argv[1]if len(sys.argv)>1 else 'work/5008_third_point_interpolation_samples.json';target=sys.argv[2]if len(sys.argv)>2 else 'work/5010_third_point_modular_rational_functions.json';data=json.load(open(source));p=data['prime'];obs=data['samples'];z=nmod_poly([0,1],p)
def reconstruct(values):
 if not any(values):return nmod_poly([],p),nmod_poly([1],p)
 for count in [24,32,48]:
  n=nmod_poly([],p);m=nmod_poly([1],p)
  for sample,y in zip(obs[:count],values[:count]):
   x=sample['u'];c=(y-int(n(x)))*pow(int(m(x)),-1,p)%p;n+=m*c;m*=z-x
  r0,r1=m,n;t0,t1=nmod_poly([],p),nmod_poly([1],p)
  while r1 and r1.degree()>=count//2:
   q,rr=divmod(r0,r1);r0,r1=r1,rr;t0,t1=t1,t0-q*t1
  if not r1 or not t1:continue
  scale=pow(int(t1.leading_coefficient()),-1,p);num,den=r1*scale,t1*scale
  if all(int(den(v['u']))and(int(num(v['u']))-values[j]*int(den(v['u'])))%p==0 for j,v in enumerate(obs)):
   return num,den
 raise ValueError('no bounded-degree rational reconstruction')
report=[]
for j in range(5):
 row=[]
 for k in range(16):
  try:
   num,den=reconstruct([v['coefficients'][j][k]for v in obs]);row.append({'numer':list(map(int,num.coeffs())),'denom':list(map(int,den.coeffs()))})
  except ValueError:row.append(None)
 report.append(row);print('MODULAR_RATIONAL_FUNCTIONS',data['functions'][j],[(k,len(v['numer'])-1,len(v['denom'])-1)for k,v in enumerate(row)if v and v['numer']],'failed',[k for k,v in enumerate(row)if v is None],flush=True)
Path(target).write_text(json.dumps({'status':'FINITE_FIELD_RATIONAL_FUNCTION_DISCOVERY_ONLY','source':source,'prime':p,'basis':data['basis_exponents_i_r_Y_eta'],'functions':data['functions'],'rational_functions':report,'seconds':time.monotonic()-st},indent=2)+'\n')
