import json
from pathlib import Path
j=json.load(open('work/285_parameter_module.json'));mons=['*'.join(f't{k}^{e}'if e!=1 else f't{k}'for k,e in enumerate(ex)if e)for ex in j['monomials']];polys=[]
for co in j['pf_coefficients']:polys.append('+'.join('('+v.replace('**','^')+')*'+mons[int(k)]for k,v in co.items()))
s='ring r=(0,x,y),(t0,t1,t2,t3,t4,t5,t6),dp;\nshort=0;\noption(redSB);option(redTail);\nideal I='+','.join(polys)+';\npoly H='+j['H0_normalized'].replace('**','^')+';\nprint("DATA_READY");\nideal G=std(I);print("GB_READY");print(size(G));print(dim(G));\nint e;poly p;for(e=1;e<=4;e++){p=H^e;print("POWER "+string(e));print(size(reduce(p,G)));if(reduce(p,G)==0){break;}}\nprint("EXPONENT "+string(e));ideal T=H^e;matrix W=lift(I,T);print("LIFT_READY");print(matrix(I)*W-matrix(T));\nint a;string ss;for(a=1;a<=nrows(W);a++){ss=string(a)+"|"+string(W[a,1]);write("work/292_direct_H0_witness.txt",ss);}\nquit;\n'
Path('work/292_direct_pfaffian.sing').write_text(s)
