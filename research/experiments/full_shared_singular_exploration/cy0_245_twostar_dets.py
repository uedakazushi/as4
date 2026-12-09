import sys,pickle
sys.path.insert(0,'code');import sympy as s
lam,x,g,U,Km,A,B,C,J,D,R,ini,base,es,tr,units=pickle.load(open('work/cy0_245_twostar.pkl','rb'));ld,xx,gg,bb,ee,ss,new,vs=pickle.load(open('work/cy0_245_twostar_ratio.pkl','rb'));BB=B.subs(base,simultaneous=True);out=[]
for I in [[1,3,5],[2,4,5]]:
 v=s.factor(s.cancel(BB[I,I].det()));print('STAR',I,'DEG',s.count_ops(v),flush=True);vr=s.factor(v.subs(ss,simultaneous=True));print(vr,flush=True);out.append(vr)
pickle.dump(out,open('work/cy0_245_twostar_dets.pkl','wb'))
