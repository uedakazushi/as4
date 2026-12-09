import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
lam,x,g,U,Km,A,B,C,J,D,R=setup();u,v,w,a,b,c=s.symbols('u v w a b c');ini={x[i]:1 for i in range(6)};ini.update(dict(zip([x[6],x[7],x[8],x[10],x[11],x[12]],[u,v,w,a,b,c])));ini.update({x[15]:u/(lam+1)-a/lam,x[16]:v/(lam+1)-b/lam,x[17]:w/(lam+1)-c/lam});DD=D.subs(ini,simultaneous=True).applyfunc(s.cancel);assert DD[:3,:3]==s.zeros(3)
cross=DD[:3,3:];diff=s.Matrix.vstack(cross[1,:]-cross[0,:],cross[2,:]-cross[0,:]);base,es,tr=elimination(diff,{},lam,retain=[u,v,w,a,b,c]);print('TRACE',tr,flush=True)
for e in es:print('EQ',s.factor(e),flush=True)
new=s.symbols('h j k n');h,j,k,n=new;sub={v:u+h,w:u+j,b:a+k,c:a+n};print('DIFFERENCES',flush=True)
for e in es:print('EQ',s.factor(e.subs(sub,simultaneous=True)),flush=True)
pickle.dump((lam,x,g,U,Km,A,B,C,J,D,R,ini,base,es,tr,(u,v,w,a,b,c),sub),open('work/cy0_245_rankone_cross.pkl','wb'))
