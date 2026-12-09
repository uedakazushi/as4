import sys,pickle,sympy as s
sys.path.insert(0,'code');from exact_multivariate_hilbert import FractionField
from verify_cy_zero_commutators_four_simple_two_rank_one_blocks_excluded import core
D,theta,aa,w,tv,small,units,mat,sol=pickle.load(open('work/cy0_248_Fzero_C3_prepare.pkl','rb'));lam,x,g,*_=D;values={theta:tv,aa:s.factor(sol[0][aa]),w:s.factor(sol[0][w])};den=12800*g**3-3200*g**2*lam-1600*g**2+192*g*lam**2+192*g*lam-8*g+2*lam+1;sat=s.symbols('sat');GB=s.groebner([den,24*g-2*lam-1,sat*lam*(lam+1)*g*(8*g-lam)*(8*g-lam-1)-1],sat,g,lam,order='grevlex');print('DENZERO_GB',list(GB),flush=True);assert list(GB)==[s.S.One]
u=units+[den,8*g+1,8*g-2*lam-1,values[aa],4*values[aa]+1];K=FractionField([lam,g]);ld={'lam':lam,'g':g};vm={lam:K.from_sympy(lam),g:K.from_sympy(g),**{k:K.from_sympy(v) for k,v in values.items()}}
from functools import lru_cache
@lru_cache(None)
def ev(ex):
 if ex in vm:return vm[ex]
 if ex.is_Rational:return K(int(ex.p))/K(int(ex.q))
 if ex.is_Add:return sum((ev(e) for e in ex.args),K.zero)
 if ex.is_Mul:
  out=K.one
  for e in ex.args:out=out*ev(e)
  return out
 if ex.is_Pow and ex.exp.is_Integer:
  n=int(ex.exp);a=ev(ex.base);out=K.one
  for _ in range(abs(n)):out=out*a
  return out if n>=0 else K.one/out
 raise ValueError(ex)
_,_,_,_,nums=pickle.load(open('work/cy0_248_Fzero_reduced.pkl','rb'));es=[]
for i,e in enumerate(nums):
 val=ev(e);num=s.sympify(str(val.n),locals=ld);f=core(num,u)
 if f!=0 and f not in es:es.append(f)
 print('FULL_RESIDUAL',i,s.factor(f),flush=True)
pickle.dump((values,u,es),open('work/cy0_248_Fzero_C3_finish.pkl','wb'));print('GB_START',flush=True);unitpoly=s.prod(core(v,[]) for v in u);GG=s.groebner(es+[sat*unitpoly-1],sat,g,lam,order='grevlex');print('FULL_GB',list(GG),flush=True)
