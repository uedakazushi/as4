import json,sympy as s
from pathlib import Path
src=json.load(open('work/292_ss_chart.json'));x,y=s.symbols('x y');vs=s.symbols('z0 z1 z2 z3 z5 z7 z9');pp=[];pc=[];hh=[];hc=[]
for f in src['pfaffians']:
 q=s.Poly(s.sympify(f).subs(x,1),*vs,domain=s.QQ[y]);co,pri=q.primitive();pp.append(pri.as_expr());pc.append(co)
for f in src['H']:
 q=s.Poly(s.sympify(f).subs(x,1),*vs,domain=s.QQ[y]);co,pri=q.primitive();hh.append(pri.as_expr());hc.append(co)
print('Hcontents',hc,flush=True);print('H0',s.factor(hh[0]),flush=True);print('H1',s.factor(hh[1]),flush=True)
Path('work/292_diagonal_data.json').write_text(json.dumps({'variables':list(map(str,vs)),'pfaffians':list(map(str,pp)),'pf_additional_contents':list(map(str,pc)),'H':list(map(str,hh)),'H_additional_contents':list(map(str,hc))},indent=2)+'\n')
base='ring r=(0,y),('+','.join(src['variables'])+'),dp;\nshort=0;option(redSB);option(redTail);\nideal I='+','.join(str(p).replace('**','^')for p in pp)+';\nideal H='+','.join(str(p).replace('**','^')for p in hh)+';\nideal G=std(I);print("DIAGONAL_GB_READY");\n'
cmd='''int a;int b;int e;poly p;ideal T;string ss;
for(a=1;a<=2;a++){for(e=1;e<=5;e++){p=H[a]^e;if(reduce(p,G)==0){break;}};print("POWER "+string(a)+" "+string(e));T[a]=p;ss=string(a)+"|"+string(e);write("work/292_diagonal_powers.txt",ss);}
matrix W=lift(I,T);print(matrix(I)*W-matrix(T));
for(a=1;a<=nrows(W);a++){for(b=1;b<=ncols(W);b++){ss=string(a)+"|"+string(b)+"|"+string(W[a,b]);write("work/292_diagonal_witness.txt",ss);}}
quit;
'''
Path('work/292_diagonal_lift.sing').write_text(base+cmd)
