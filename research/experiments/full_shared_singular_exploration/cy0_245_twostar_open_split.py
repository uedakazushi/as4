import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_inactive_shared_vertex_excluded import isunit
D,sub,nums,allowed,q=pickle.load(open('work/cy0_245_twostar_open.pkl','rb'));lam,x,g,base,es,ss,new,(u,t,V,W,b,c)=D;tag=sys.argv[1];F=V*c-(lam+1)*V+lam*c;G=V+c
if tag=='F':sub2={c:(lam+1)*V/(V+lam)};allowed+=[V+lam]
elif tag=='G':sub2={c:-V}
else:sub2={};allowed+=[F,G]
newnum=[]
for e in nums:
 n=s.factor(s.cancel(e.subs(sub2,simultaneous=True))).as_numer_denom()[0]
 if not n:continue
 n=s.prod(f**k for f,k in s.factor_list(n)[1] if not isunit(f,allowed));newnum.append(s.expand(n))
hom=[n for n in newnum if not n.has(q)];lin=[n for n in newnum if n.has(q)];rr=s.factor(s.resultant(*lin,q));rr=s.prod(f**k for f,k in s.factor_list(rr)[1] if not isunit(f,allowed)) if rr else s.S.Zero;
if rr:hom.append(s.expand(rr))
for n in sorted(hom,key=s.count_ops):print('EQ',s.count_ops(n),s.factor(n) if s.count_ops(n)<250 else'large',flush=True)
pickle.dump((D,sub,sub2,newnum,hom,allowed,q),open('work/cy0_245_twostar_open_split_'+tag+'.pkl','wb'))
