import sys
from pathlib import Path
sys.path.insert(0,'code')
sys.path.insert(0,'work')
from importlib import import_module
D=import_module('903_finite_three_model').model('simple3_lambda1');v=D['variables'];R=D['ring'];cases={'v11one':{11:1,13:1,0:0,1:0,3:0,4:0,9:0,12:0,14:0,6:0,10:0,5:2},'v12one':{12:1,11:0,0:-1/2,1:-v[14]/2,5:2*v[13],6:0,10:0},'v14one':{14:1,12:0,11:0,0:0,1:-1/2,5:2*v[13],6:0,10:0},'core':{11:0,12:0,14:0,0:0,1:0,5:2*v[13],6:0,10:0}}
for name,su in cases.items():
 def sub(pp):
  for j,co in su.items():pp=pp.compose(v[j],R.from_expr(co.as_expr()) if hasattr(co,"as_expr") else R(co))
  return pp
 equations={}
 for pp in D['generators']:
  q=sub(pp)
  if q:q=q.monic();equations[tuple(q.terms())]=q
 pf=sub(D['pfaffian']);prefix='work/907_finite3_simple3_lambda1_'+name;variables=[str(x)for j,x in enumerate(v)if j not in su]+['h'];script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(str(pp).replace('**','^')for pp in equations.values())+',h*('+str(pf).replace('**','^')+')-1;\nideal G=slimgb(J);print("SIZE");size(G);print("DIM");dim(G);write("'+prefix+'_basis.txt",string(G));print("COMPLETED");quit;\n';Path(prefix+'.sing').write_text(script)
print('CURV4_CHARTS_GENERATED',flush=True)
