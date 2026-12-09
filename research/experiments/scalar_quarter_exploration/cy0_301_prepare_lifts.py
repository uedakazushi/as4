import json,sympy as s
from pathlib import Path
cases=json.load(open('work/301_line_k3.json'));u=s.symbols('u:14');out=[]
recipes=[('rank2_zero',0,{},'hom'),('fixed_d',4,{},'hom'),('open_one',6,{},'hom'),('fixed_c_one',3,{u[10]:1},'H'),('open_zero_u9one',5,{u[8]:0,u[9]:1},'H'),('open_zero_u8one',5,{u[8]:1},'base'),('open_zero_y0',5,{u[8]:1,u[9]:0,u[1]:0,u[11]:0},'y0')]
for name,ci,sub,kind in recipes:
 rec=cases[ci];free=[v for v in u[:rec['kernel_dimension']]if v not in sub];P=[s.Poly(s.sympify(v).subs(sub,simultaneous=True),*free)for v in rec['pfaffians']];H=[s.sympify(v).subs(sub,simultaneous=True).expand()for v in rec['H']]
 if kind=='hom':
  var=u[7]if name=='open_one'else u[9];es=[2,1,1,1,1,1]if name=='open_one'else[2,1,2,1,1,1];T=[var*h**e for h,e in zip(H,es)]
 elif kind=='H':T=H
 elif kind=='base':T=[u[1],u[11],2*u[4]*u[9]-u[2]*u[10]+u[3]-2*u[4]]
 else:T=[u[6],u[7],u[3]-2*u[4],u[2]*H[2]]+[H[j]for j in[0,1,3,4,5]]
 T=[s.Poly(v,*free)for v in T];T=[v for v in T if v];print(name,len(T),flush=True)
 def sf(p):return '+'.join('('+str(co)+')*'+('*'.join(str(v)+'^'+str(e)for v,e in zip(free,m)if e)or'1')for m,co in p.terms())or'0'
 txt='ring r=0,('+','.join(map(str,free))+'),dp;short=0;option(redSB);ideal I='+','.join(sf(p)for p in P)+';ideal T='+','.join(sf(p)for p in T)+';ideal G=std(I);print("REMAINDERS");print(reduce(T,G));matrix W=lift(I,T);print("IDENTITIES");print(matrix(I)*W-matrix(T));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){write("work/301_'+name+'_witness.txt",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}quit;\n';Path('work/301_'+name+'_lift.sing').write_text(txt)
 out.append({'name':name,'case_index':ci,'substitution':{str(k):str(v)for k,v in sub.items()},'pfaffians':[str(p.as_expr())for p in P],'H':list(map(str,H)),'targets':[str(t.as_expr())for t in T]})
Path('work/301_membership_charts.json').write_text(json.dumps(out,indent=2)+'\n')
