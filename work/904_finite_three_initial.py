import sys
from pathlib import Path
sys.path.insert(0,'code');sys.path.insert(0,'work')
from importlib import import_module
model=import_module('903_finite_three_model').model
name=sys.argv[1];D=model(name);print('MODEL',name,'GENS',len(D['generators']),'PAIRS',D['free_pairs'],flush=True)
for j in range(6,12):print('KROW',j,list(D['matrix'][j,:6]),flush=True)
for char in(0,1009):
 prefix=f'work/904_finite3_{name}_{char}';v=D['variables'];script='ring r='+str(char)+',('+','.join(map(str,v))+',h),dp;\nideal J='+','.join(str(pp).replace('**','^')for pp in D['generators'])+',h*('+str(D['pfaffian']).replace('**','^')+')-1;\nideal G=slimgb(J);print("SIZE");size(G);print("DIM");dim(G);write("'+prefix+'_basis.txt",string(G));print("COMPLETED");quit;\n';Path(prefix+'.sing').write_text(script)
