import sys,pickle,sympy as s
from functools import reduce
sys.path.insert(0,'code');from verify_cy_zero_commutators_four_simple_inactive_shared_vertex_excluded import isunit
units,images,es=pickle.load(open('work/cy0_248_Fzero_C3_support.pkl','rb'));basis=pickle.load(open('work/cy0_248_Fzero_C3_support_gb.pkl','rb'));lam,g=s.symbols('lam g');GG=s.groebner(basis,g,lam,order='grevlex',domain=s.QQ);LL=GG.fglm('lex');target=lam**12*(lam-1)**5*(lam+1)**12*(lam+2)**5*(2*lam+1)**5;assert LL.reduce(target)[1]==0;report={}
for lv in [s.S.One,s.Integer(-2),-s.Rational(1,2)]:
 polys=[s.Poly(e.subs(lam,lv),g,domain=s.QQ) for e in es];gc=reduce(lambda a,b:a.gcd(b),polys).as_expr();allowed=[s.cancel(e.subs(lam,lv)) for e in units+images];assert all(not e.has(s.zoo,s.nan) for e in allowed);assert isunit(gc,allowed);print('EXCEPTION',lv,'GCD',s.factor(gc),'KNOWN_UNIT',flush=True);report[str(lv)]=str(s.factor(gc))
pickle.dump((target,report),open('work/cy0_248_Fzero_C3_exceptional_finish.pkl','wb'));print('C3_FULL_SUPPORT_ALL_PARAMETERS_EXCLUDED',flush=True)
