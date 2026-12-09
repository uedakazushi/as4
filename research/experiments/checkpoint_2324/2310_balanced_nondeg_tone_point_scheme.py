import runpy,json,itertools,time,sys,re
from pathlib import Path
from sympy.polys.rings import ring
ns=runpy.run_path('work/2304_balanced_nondeg_tone_candidate.py');globals().update(ns)
from scalar_quarter_nonreduced_211_cas import replay
p1,p2,p3=s.symbols('p1 p2 p3');PR,*pg=ring((p1,p2,p3),K);pp=[PR.one]+pg;raw=R.to_list();M=[[sum((pp[j]*PR(raw[4*i+j][col])for j in range(4)),PR.zero)for i in range(4)]for col in range(6)];polys=[]
for ix in itertools.combinations(range(6),4):
 q=PR.zero
 for perm in itertools.permutations(range(4)):
  term=PR((-1)**sum(perm[i]>perm[j]for i in range(4)for j in range(i+1,4)))
  for i,j in enumerate(perm):term*=M[ix[i]][j]
  q+=term
 if q:polys.append(q)
assert len(polys)==15;theta=s.Symbol('theta')
def cs(co):
 cc=co.to_list();return str(sum(s.Rational(int(c.numerator),int(c.denominator))*theta**(len(cc)-1-j)for j,c in enumerate(cc))).replace('**','^')
def st(poly):
 out=[]
 for mon,co in poly.items():out.append('('+cs(co)+')' + ''.join('*'+str(g)+'^'+str(int(e))for g,e in zip((p1,p2,p3),mon)if e))
 return '+'.join(out)or'0'
fix=lambda txt:re.sub(r'(\w+)\^(\d+)',r'(\1^\2)',txt)
head=['ring r=(0,theta),(p1,p2,p3),dp;','minpoly='+fix(cs(K.mod))+';','ideal I='+','.join(fix(st(p))for p in polys)+';','option(redSB);ideal G=std(I);ideal RED=reduce(I,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("source");}}print("DIM_VDIM");print(dim(G));print(vdim(G));','ring rl=(0,theta),(p1,p2,p3),lp;','minpoly='+fix(cs(K.mod))+';','ideal L=fglm(r,G);print("LEFT_POINT_LEX_BEGIN");print(L);print("LEFT_POINT_LEX_END");list FF;poly univ;int dmax=-1;for(j=1;j<=ncols(L);j++){if(subst(subst(L[j],p1,0),p2,0)==L[j] && deg(L[j])>dmax){univ=L[j];dmax=deg(L[j]);}}if(dmax<0){ERROR("no univariate");}FF=factorize(univ);print("LEFT_POINT_FACTOR_BEGIN");print(FF);print("LEFT_POINT_FACTOR_END");print("TONE_LEFT_POINT_EXACT_QQ_PASS");quit;'];src='\n'.join(head)+'\n';Path('work/2310_balanced_nondeg_tone_left_points.sing').write_text(src);print('ORIGINAL_LEFT_POINT_MINORS',len(polys),'KMINPOLY',cs(K.mod),flush=True)
try:
 out=replay(src,'balanced_nondeg_tone_left_points','scalar_quarter_Kronecker_samples_discovery','TONE_LEFT_POINT_EXACT_QQ_PASS',timeout=35,return_stdout=True);print(out['stdout'],flush=True)
except Exception as e:out={'status':'UNRESOLVED','reason':type(e).__name__+':'+str(e)[-5000:]};print(out,flush=True)
Path('work/2310_balanced_nondeg_tone_left_points.json').write_text(json.dumps(out,indent=2)+'\n')
