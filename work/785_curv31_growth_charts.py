import sys
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_nonreduced_211_model import build_model
D=build_model(False,'curvilinear31');v=D['variables'];R=D['ring'];cases={'F1_v2one':{0:0,1:1,6:0,2:1,3:0,11:0},'F6_v2one':{0:0,1:0,6:1,2:1,3:0,7:0,11:0},'Fzero_v2one':{0:0,1:0,6:0,2:1,3:0,7:0,11:0},'F1_rhoone':{0:0,1:1,6:0,2:0,16:None},'F6_rhoone':{0:0,1:0,6:1,2:0,16:None},'Fzero_rhoone':{0:0,1:0,6:0,2:0,16:None}}
for name,su in cases.items():
 if 16 in su and su[16] is None:su[16]=v[3]-v[7]/2-1
 def sub(pp):
  for j,co in su.items():pp=pp.compose(v[j],R.from_expr(co.as_expr()) if hasattr(co,"as_expr") else R(co))
  return pp
 equations={}
 for pp in D['generators']:
  q=sub(pp)
  if q:q=q.monic();equations[tuple(q.terms())]=q
 pf=sub(D['pfaffian']);prefix='work/785_curv31_'+name;variables=[str(x)for j,x in enumerate(v)if j not in su]+['h'];script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(str(pp).replace('**','^')for pp in equations.values())+',h*('+str(pf).replace('**','^')+')-1;\nideal G=slimgb(J);print("SIZE");size(G);print("DIM");dim(G);write("'+prefix+'_basis.txt",string(G));print("COMPLETED");quit;\n';Path(prefix+'.sing').write_text(script)
print('FOUR_CURV31_FLAG_CHARTS_GENERATED',flush=True)
