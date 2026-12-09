import sympy as S,json,time
from pathlib import Path
st=time.monotonic();h,x,y,z,u,v=S.symbols('h x y z u v');H=h**3-y*h*h+x*h-1;R=S.Poly(S.resultant(H,h**6-z*h**3+1,h),z);print('RESULTANT',S.factor(R.as_expr()),flush=True)
def rewrite(q):
 dd=S.Poly(S.expand(q),x,y).as_dict();out=0
 @__import__('functools').lru_cache(None)
 def power(k):
  if k==0:return S.Integer(2)
  if k==1:return v
  return S.expand(v*power(k-1)-u**3*power(k-2))
 for (a,b),c in dd.items():
  if a==b:out+=c*u**a
  elif a>b:
   assert(a-b)%3==0 and dd.get((b,a),0)==c;out+=c*u**b*power((a-b)//3)
 return S.expand(out)
coef=[rewrite(q)for q in R.all_coeffs()];T=sum(q*z**(3-j)for j,q in enumerate(coef));print('CUBIC_U_V',S.factor(T),flush=True);assert S.expand(T.subs({u:x*y,v:x**3+y**3})-R.as_expr())==0;Path('work/3660_descended_cubic_report.json').write_text(json.dumps({'resultant':str(R.as_expr()),'descended_cubic':str(T),'coefficients':[str(q)for q in coef],'seconds':time.monotonic()-st},indent=2)+'\n')
