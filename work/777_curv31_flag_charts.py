import sys
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_nonreduced_211_model import build_model
D=build_model(False,'curvilinear31');v=D['variables'];R=D['ring'];cases={'F0one':{0:1,1:0,6:0},'F1one':{0:0,1:1,6:0},'F6one':{0:0,1:0,6:1},'Fzero':{0:0,1:0,6:0}}
for name,su in cases.items():
 def sub(pp):
  for j,co in su.items():pp=pp.compose(v[j],R(co))
  return pp
 equations={}
 for pp in D['generators']:
  q=sub(pp)
  if q:q=q.monic();equations[tuple(q.terms())]=q
 pf=sub(D['pfaffian']);prefix='work/777_curv31_'+name;variables=[str(x)for j,x in enumerate(v)if j not in su]+['h'];script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(str(pp).replace('**','^')for pp in equations.values())+',h*('+str(pf).replace('**','^')+')-1;\nideal G=slimgb(J);print("SIZE");size(G);print("DIM");dim(G);write("'+prefix+'_basis.txt",string(G));print("COMPLETED");quit;\n';Path(prefix+'.sing').write_text(script)
print('FOUR_CURV31_FLAG_CHARTS_GENERATED',flush=True)
