from pathlib import Path
exec(Path('work/5487_general_Sunit_source_probe.py').read_text().split("report={'status'")[0])
import sympy as S
CC=[[zero]*12 for _ in range(12)]
for (a,b),row in zip(itertools.combinations(range(12),2),family['global_kernel_numerator']):CC[a][b]=sum((param(s)*v for s,v in zip(row,V)),zero);CC[b][a]=-CC[a][b]
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1)**(j+1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
P=pf(tuple(range(6)));Phi=[pf(tuple(range(6))+(a,b))for a,b in itertools.combinations(range(6,12),2)];syms=S.symbols('A H C D f j w z');AA,HH,CCs,DD,ff,jj,ww,zz=syms
for branch in ['2H+tf','H+C']:
 images=[A,-f/2 if branch=='2H+tf'else H,-H if branch=='H+C'else C,D,f,j,ctx.constant(-4),w,ctx.constant(2),ctx.constant(3),one]
 polys=[q.compose(*images)for q in Q+Phi];pp=P.compose(*images)
 def cv(poly):return S.sympify(sum(S.Rational(int(co.numerator),int(co.denominator))*S.prod(v**int(e)for v,e in zip([AA,HH,CCs,DD,ff,jj,S.Integer(0),ww,S.Integer(0),S.Integer(0),S.Integer(0)],ex))for ex,co in poly.to_dict().items()))
 F=[cv(q)for q in polys];F.append(zz*cv(pp)-1);vars=[v for v in syms if any(v in g.free_symbols for g in F)]
 F=[S.Poly(g,*vars,domain=S.QQ).clear_denoms()[1].as_expr()for g in F]
 print('GF_BOUNDARY_START',branch,'vars',list(map(str,vars)),time.monotonic()-st,flush=True);G=S.groebner(F,*vars,modulus=65537,order='grevlex');print('GF_BOUNDARY_GROEBNER',branch,'unit',G.contains(S.Integer(1)),'size',len(G.polys),'seconds',time.monotonic()-st,flush=True)
