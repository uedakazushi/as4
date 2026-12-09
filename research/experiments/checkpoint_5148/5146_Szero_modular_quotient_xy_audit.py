from pathlib import Path
import sympy as S,json,time,itertools
from sympy.polys.orderings import monomial_key
from flint import nmod_mat
st=time.monotonic();names='A B C D f j p x y';syms=S.symbols(names);loc=dict(zip(names.split(),syms));txt=Path('work/5142_Szero_Gamma_satP_grevlex_2GiB.out').read_text();txt=txt[txt.index('['):txt.rindex(']')+1].replace('^','**');gb=S.sympify(txt,locals=loc);pmod=65537;key=monomial_key('grevlex');ps=[S.Poly(q,*syms,modulus=pmod)for q in gb];leading=[max(q.monoms(),key=key)for q in ps];x,y=syms[-2:]
def nf(expr):return S.Poly(S.reduced(expr,gb,*syms,order='grevlex',modulus=pmod)[1],*syms,modulus=pmod)
for e in range(1,5):
 rem=nf((x*y-33)**e);print('XY33_POWER_REMAINDER',e,len(rem.terms())if not rem.is_zero else 0,time.monotonic()-st,flush=True)
 if rem.is_zero:break
std={(0,)*len(syms)};front=list(std)
while front:
 es=front.pop()
 for j in range(len(syms)):
  v=list(es);v[j]+=1;v=tuple(v)
  if v in std or any(all(a<=b for a,b in zip(l,v))for l in leading):continue
  std.add(v);front.append(v);assert len(std)<1000
basis=sorted(std,key=key);print('STANDARD_MONOMIAL_COUNT',len(basis),flush=True);index={m:j for j,m in enumerate(basis)};M=[[0]*len(basis)for _ in basis]
for j,m in enumerate(basis):
 expr=x*y
 for a,e in zip(syms,m):expr*=a**e
 rem=nf(expr)
 for mon,co in rem.terms():
  if co:M[index[mon]][j]=int(co)%pmod
mat=nmod_mat(M,pmod);cp=mat.charpoly();fac=[(str(q),e)for q,e in cp.factor()[1]];print('MULTIPLICATION_XY_CHARPOLY_FACTORS',fac,time.monotonic()-st,flush=True)
Path('work/5146_Szero_modular_quotient_xy_audit.json').write_text(json.dumps({'status':'MODULAR_DISCOVERY_SZERO_XY_QUOTIENT_AUDIT','characteristic':pmod,'standard_monomials':basis,'dimension':len(basis),'multiplication_xy_characteristic_polynomial':str(cp),'factorization':fac,'seconds':time.monotonic()-st},indent=2)+'\n')
