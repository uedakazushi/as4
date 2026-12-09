from pathlib import Path
import sys,json,time,itertools,importlib.util
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();spec=importlib.util.spec_from_file_location('Ktensor_probe','work/5344_Szero_K_generic_tensors.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);d=m.construct('.');F=d['F'];B=d['B'];h=d['h'];r=d['r'];V=d['V'];W=d['W'];x=d['x'];y=d['y'];ii=d['ii'];z=F.zero
pc=fmpq_mpoly_ctx.get(('x','y','t'));data=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json'))
cache={}
def parameter(txt):
 if txt not in cache:cache[txt]=sum((F(int(c.numerator))/int(c.denominator)*x**int(a)*y**int(b)for(a,b,t),c in fmpq_mpoly(txt,pc).to_dict().items()if not t),z)
 return cache[txt]
raw=[sum((parameter(q)*v for q,v in zip(row,V)),z)for row in data['reflection_T']];scale=-raw[6];normalized=[v/scale for v in raw]
def pol(p,H):return sum((F(int(c.numerator))/int(c.denominator)*H**int(ex[0])for ex,c in p.to_dict().items()),z)
def sub(v,H,sg):
 def base(q):return(pol(q.real,H)+ii*pol(q.imag,H))/pol(q.den,H)
 return base(v.a)+sg*r*base(v.b)
choices=[]
for sg in [1,-1]:
 if normalized==[sub(v,1/h,sg)for v in V]:choices.append(sg)
assert len(choices)==1;sg=choices[0];assert -(raw[1]+2*raw[8])/(4*raw[6])==1/h
print('ACTUAL_J_COORDINATE_MATCH','r_sign',sg,'scalar',str(scale),'scalar_minus_h2',scale==-h*h,time.monotonic()-st,flush=True)
perm=[3,2,1,0]
for a,b,c,e in itertools.product(range(4),repeat=4):
 j=64*a+16*b+4*c+e;k=64*perm[a]+16*perm[b]+4*perm[c]+perm[e];assert W[k]==scale*sub(W[j],1/h,sg)
family=d['data'];pairs=list(itertools.combinations(range(12),2));fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[(fw[pairs[k][0]]+fw[pairs[k][1]])%6 for k in family['compact_free_rows']];gw=[0,5,2,1]
def weights(v):
 out=set()
 for rpow,leaf in enumerate([v.a,v.b]):
  if not leaf:continue
  dw={4*int(e[0])%6 for e in leaf.den.monoms()};assert len(dw)==1
  for poly in [leaf.real,leaf.imag]:
   out.update((4*int(e[0])+3*rpow-next(iter(dw)))%6 for e in poly.monoms())
 return out
for k,v in enumerate(V):assert not v or weights(v)=={(vc[k]-vc[6])%6},(k,weights(v),(vc[k]-vc[6])%6)
for a,b,c,e in itertools.product(range(4),repeat=4):
 v=W[64*a+16*b+4*c+e]
 assert not v or weights(v)=={(gw[a]+gw[b]+gw[c]+gw[e]-vc[6])%6}
report={'status':'PASS_ACTUAL_ALL_PARAMETER_KFAMILY_D_AND_J_TENSOR_ACTIONS','J_r_sign':sg,'J_scalar_minus_h_squared':scale==-h*h,'J_full_12_coordinate_and_256_tensor_identities':True,'D_q6_full_12_coordinate_and_256_tensor_weights':True,'D_compact_weights':vc,'C_weight':vc[6],'parameter_actions':'D(q):h->q4h,r->q3r; J:h->1/h,r->'+str(sg)+'*r','all_closed_action_scalars_units_on_h_nonzero':scale==-h*h,'seconds':time.monotonic()-st};Path('work/5347_Szero_K_tensor_actions.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)
