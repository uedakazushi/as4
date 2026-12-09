import sys
from pathlib import Path
sys.path.insert(0,'code')
sys.path.insert(0,'work')
from importlib import import_module
D=import_module('830_planar_model').model('planar_double211');v=D['variables'];R=D['ring'];cases={'v4one':{4:1,7:0,13:(v[8]+v[9])/2-v[12]},'Lone':{4:0,11:1-v[1]-v[2],13:(v[8]+v[9])/2-v[12]},'rhoone':{4:0,11:-v[1]-v[2],13:(v[8]+v[9])/2-v[12]-1}}
for name,su in cases.items():
 def sub(pp):
  for j,co in su.items():pp=pp.compose(v[j],R.from_expr(co.as_expr()) if hasattr(co,"as_expr") else R(co))
  return pp
 equations={}
 for pp in D['generators']:
  q=sub(pp)
  if q:q=q.monic();equations[tuple(q.terms())]=q
 pf=sub(D['pfaffian']);prefix='work/882_planar_double211_'+name;variables=[str(x)for j,x in enumerate(v)if j not in su]+['h'];script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(str(pp).replace('**','^')for pp in equations.values())+',h*('+str(pf).replace('**','^')+')-1;\nideal G=slimgb(J);print("SIZE");size(G);print("DIM");dim(G);write("'+prefix+'_basis.txt",string(G));print("COMPLETED");quit;\n';Path(prefix+'.sing').write_text(script)
print('CURV4_CHARTS_GENERATED',flush=True)
