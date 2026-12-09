from pathlib import Path
from flint import fmpq_poly
import json,struct,subprocess
q=fmpq_poly([0,1]);cases=[('linear_coprime',q+2,q+3,True),('rational_bezout',q*q+2,q+2,True),('nonprimitive_coefficients',2*q+4,4*q+12,True),('forbidden_common_factor',(q+2)*(q+3),(q+2)*(q+4),False)];out=[]
for name,a,b,expected in cases:
 path=Path('work/4384_'+name+'.bin')
 with path.open('wb')as f:
  f.write(struct.pack('<IIII',0x4153344B,0,2,1))
  for j,poly in enumerate([a,b,fmpq_poly([1])]):
   ts=[(k,int(c))for k,c in enumerate(poly.coeffs())if c];f.write(struct.pack('<IIQI',j,1,0,len(ts)))
   for k,c in ts:
    ss=str(c).encode();f.write(struct.pack('<II',k,len(ss)));f.write(ss)
 prefix='work/4384_'+name;r=subprocess.run(['work/4383_localized_D_admissible',str(path),prefix,'5','--discover'],text=True,capture_output=True,check=True);Path(prefix+'.txt').write_text(r.stdout+r.stderr);d=json.load(open(prefix+'_report.json'));assert ('ALL_TARGETS_ZERO'in d['status'])==expected,(name,d);out.append({'name':name,'report':d})
Path('work/4384_bezout_controls.json').write_text(json.dumps({'status':'PASS_BEZOUT_RATIONAL_DENOM_NONPRIMITIVE_AND_FORBIDDEN_FACTOR_CONTROLS','records':out},indent=2)+'\n');print('PASS_BEZOUT_RATIONAL_DENOM_NONPRIMITIVE_AND_FORBIDDEN_FACTOR_CONTROLS',flush=True)
