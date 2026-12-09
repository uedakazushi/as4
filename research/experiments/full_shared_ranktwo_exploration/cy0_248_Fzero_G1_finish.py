import sys,pickle,sympy as s
sys.path.insert(0,'code');from verify_cy_zero_commutators_four_simple_two_rank_one_blocks_excluded import core
D,theta,aa,w,nums=pickle.load(open('work/cy0_248_Fzero_reduced.pkl','rb'));lam,x,g,*_=D;gv=-(lam+1)*theta/(8*(lam-theta));A=2*lam+1-theta;B=(lam+2)*theta-lam;sat=s.symbols('sat');units=[lam,lam+1,theta,theta-lam,lam**2+theta]
# On A*B !=0 the two linear invariant equations force aa=-1/12 and this w.
ss={g:gv,aa:-s.Rational(1,12),w:(lam+1)*B/(12*(lam-theta)**2)};es=[core(e.subs(ss,simultaneous=True),units+[A,B]) for e in nums];print('OPEN_FACTORS',[s.factor(e) for e in es],flush=True);GB=s.groebner(es+[sat*s.prod(units)*A*B-1],sat,theta,lam,order='grevlex');print('OPEN_GB',list(GB),flush=True);pickle.dump((ss,es,list(GB)),open('work/cy0_248_Fzero_G1_open.pkl','wb'))
for tag,tv in [('A',2*lam+1),('B',lam/(lam+2))]:
 ss={theta:tv,g:s.factor(gv.subs(theta,tv))};es=[s.factor(s.cancel(e.subs(ss,simultaneous=True))).as_numer_denom()[0] for e in nums];un=s.factor(s.prod(units).subs(theta,tv)).as_numer_denom()[0]*aa*(4*aa+1)*(lam+2 if tag=='B' else 1)
 print('BOUNDARY_START',tag,flush=True);GB=s.groebner(es+[sat*un-1],sat,w,aa,lam,order='grevlex');print('BOUNDARY_GB',tag,list(GB),flush=True);pickle.dump((ss,es,list(GB)),open('work/cy0_248_Fzero_G1_'+tag+'.pkl','wb'))
