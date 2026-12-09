import sys,pickle,sympy as s
sys.path.insert(0,'code');from verify_cy_zero_commutators_four_simple_two_rank_one_blocks_excluded import core
units,cy,qreq=pickle.load(open('work/cy0_248_Fzero_C3_required_Q.pkl','rb'));lam,g=s.symbols('lam g');A=320*g**2-64*g*lam-32*g-1;B=320*g**2-48*g*lam-16*g-2*lam-3;C=320*g**2-48*g*lam-32*g+2*lam-1;fs=[A,B,(8*g-1)*C];es=[]
for e,f in zip(cy,fs):
 q,r=s.div(e,f,g,lam);assert r==0;es.append(q)
print('SEXTIC_OPS',[s.count_ops(e) for e in es],flush=True);shortunits=[lam,lam+1,g,8*g-lam,8*g-lam-1,8*g-1,8*g+1,8*g-2*lam-1,A,B,C]
records=[]
for n in range(8):
 print('GB_START',n,flush=True);GG=s.groebner(es,g,lam,order='grevlex');print('GB',n,'LEN',len(GG),flush=True)
 for e in GG:print('BASIS',s.factor(e),flush=True)
 records.append(list(GG))
 if list(GG)==[s.S.One]:break
 new=list(dict.fromkeys(core(e,shortunits) for e in GG));
 if new==es:break
 es=new
pickle.dump((fs,es,records),open('work/cy0_248_Fzero_C3_sextics.pkl','wb'))
