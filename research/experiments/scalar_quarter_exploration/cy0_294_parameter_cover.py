import json,re,sympy as s
from pathlib import Path
x,y=s.symbols('x y');known=[x,y,x-1,y-1,x-y,x-y-1,x+y-1];records=[]
for fn in ['work/294_polynomial_witness.json','work/294_third_polynomial_witness.json','work/294_alt_polynomial_witness.json']:
 d=json.load(open(fn));D=s.sympify(d['multiplier'].replace('^','**'));coef,fac=s.factor_list(D);extra=[(f,e)for f,e in fac if not any(s.Poly(f,x,y).monic()==s.Poly(g,x,y).monic()for g in known)];assert len(extra)==1 and extra[0][1]==1;F=extra[0][0];records.append({'file':fn,'extra':str(F),'known_multiplier':str(s.cancel(D/F))});print('EXTRA_DEGREE',s.Poly(F,x,y).total_degree(),flush=True)
G=x*y*(x-1)*(y-1)*(x-y)
script='LIB "primdec.lib";ring r=0,(x,y),dp;short=0;option(redSB);ideal I='+','.join(r['extra'].replace('**','^')for r in records)+';poly Q='+str(s.expand(G)).replace('**','^')+';list S=sat_with_exp(I,ideal(Q));print("PARAMETER_SAT");print(S);ideal T=Q^S[2];matrix W=lift(I,T);print(matrix(I)*W-matrix(T));int a;for(a=1;a<=3;a++){write("work/294_parameter_cover_witness.txt",string(a)+"|"+string(W[a,1]));}write("work/294_parameter_cover_exponent.txt",S[2]);quit;\n'
Path('work/294_parameter_cover.sing').write_text(script);Path('work/294_parameter_factors.json').write_text(json.dumps({'localizer':str(G),'records':records},indent=2)+'\n')
