import sympy as s,json
from pathlib import Path
u=s.symbols('u:12');a,p,ss,e,tt,q,f,g,h,j,r,v=u
F=[]
for z in [p,q]:F.extend([z*u[k]for k in [0,3,6,7,8,9,10,11]]+[z*(ss-tt),z*(tt**2-2*p*q)])
F+=[2*a*g+ss*tt-2*p*q-2*tt*r-2*ss*v-4*r*v,(f*h-e*j)*(r+v),(f*h-e*j)*g,(f*h-e*j)*(ss-tt),e**2*g-ss*e*h+tt*e*h+a*h*h,2*ss*e*g+tt*tt*h-2*a*g*h-4*e*g*v+4*h*v*v]
Path('work/290_edge_coverage_generators.json').write_text(json.dumps(list(map(str,F)),indent=2)+'\n')
cmd='''LIB "primdec.lib";
< "work/286_edge_data.sing";
option(redSB);option(redTail);
ideal GB=std(I);
ideal F='''+','.join(str(s.expand(z)).replace('**','^')for z in F)+''';
int a;int b;int e;poly p;ideal T;string ss;
for(a=1;a<=size(F);a++){for(e=1;e<=4;e++){p=F[a]*H[1]^e;if(reduce(p,GB)==0){break;}};print("POWER "+string(a)+" "+string(e));T[a]=p;ss=string(a)+"|"+string(e);write("work/290_edge_coverage_powers.txt",ss);}
matrix W=lift(I,T);
print(matrix(I)*W-matrix(T));
for(a=1;a<=nrows(W);a++){for(b=1;b<=ncols(W);b++){ss=string(a)+"|"+string(b)+"|"+string(W[a,b]);write("work/290_edge_coverage_witness.txt",ss);}}
quit;
'''
Path('work/290_edge_coverage_lift.sing').write_text(cmd)
