from pathlib import Path
import json,sys
from flint import fmpq,fmpq_poly
sys.path.insert(0,'code');from first_I_double_cubic_simple_marked_growth import build_simple_marked_chart
m=build_simple_marked_chart('.');T=fmpq_poly([0,1]);planes=[]
for j,v in enumerate(m['V']):
 groups={}
 for ex,c in v.real.to_dict().items():
  dd=groups.setdefault((ex[1],ex[2]),{});dd[ex[3]]=dd.get(ex[3],fmpq(0))+c*2**int(ex[0])
 den={}
 for ex,c in v.den.to_dict().items():
  assert not ex[1]and not ex[2];den[ex[3]]=den.get(ex[3],fmpq(0))+c*2**int(ex[0])
 d=fmpq_poly([den.get(i,0)for i in range(max(den,default=0)+1)]);row=[];b=[0,1,0,1,1,0,1,0,1,0,0,1][j]
 for key in [(1,0),(0,1),(0,0)]:
  dd=groups.get(key,{});n=fmpq_poly([dd.get(i,0)for i in range(max(dd,default=0)+1)])
  if key!=(0,1):n*=T
  if b:assert n(0)==0;n//=T
  assert all(not n[i]for i in range(1,len(n),2))and all(not d[i]for i in range(1,len(d),2));n=fmpq_poly([n[i]for i in range(0,len(n),2)]);dn=fmpq_poly([d[i]for i in range(0,len(d),2)]);g=n.gcd(dn);n//=g;dn//=g;row.append({'n':list(map(str,n.coeffs())),'d':list(map(str,dn.coeffs()))})
 planes.append(row)
Path('work/5730_double_r2_simple_plane.json').write_text(json.dumps({'status':'EXACT_WEIGHTED_SIMPLE_MARKED_PLANE_NOT_ORIGINAL_EXHAUSTION','matrix':planes,'coordinates':['Z4','Z5','Z11']},indent=2)+'\n');print('EXACT_SIMPLE_MARKED_PLANE_READY')
