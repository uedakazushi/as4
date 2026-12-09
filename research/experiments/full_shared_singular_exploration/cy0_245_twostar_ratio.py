import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
lam,x,g,U,Km,A,B,C,J,D,R,ini,base,es,tr,units=pickle.load(open('work/cy0_245_twostar.pkl','rb'));u,t,V,W,b,c=s.symbols('u t V W b c');a=lam**2*u*t/(lam+1)**2;ss={x[6]:u,x[7]:u*V,x[8]:u*W,x[10]:a,x[11]:a*b,x[12]:a*c};new=[s.factor(e.subs(ss,simultaneous=True)) for e in es]
for e in new:print('EQ',s.factor(e/u**2) if s.cancel(e/u**2).is_polynomial(u,t,V,W,b,c) else s.factor(e),flush=True)
pickle.dump((lam,x,g,base,es,ss,new,(u,t,V,W,b,c)),open('work/cy0_245_twostar_ratio.pkl','wb'))
