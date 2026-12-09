from pathlib import Path
import json,sympy as S,re
M=json.load(open('work/4496_discriminant_constructed_branches.json'))['simple'];rr,sv,fv,ss,ff=S.symbols('rr v4 v5 ss ff');old=Path('work/4499_discriminant_affine_QQr.sing').read_text().split('ring new=')[0];V=list(map(S.sympify,M['coords']))
def fmt(z):
 terms=[]
 for m,c in S.Poly(S.expand(z),ss,ff).terms():
  co=re.sub(r'([a-zA-Z][a-zA-Z0-9_]*)\^(\d+)',r'(\1^\2)',str(S.factor(c)).replace('**','^'));terms.append('('+co+')'+''.join('*('+str(v)+('^'+str(e)if e>1 else'')+')'for v,e in zip([ss,ff],m)if e))
 return '+'.join(terms)or'0'
for case in ['affine','boundary']:
 vv=[]
 for z in V:
  poly=S.Poly(S.cancel(z),sv,fv);vv.append(poly.coeff_monomial(sv)*ss+poly.coeff_monomial(fv)*ff+(poly.coeff_monomial(1)if case=='affine'else 0))
 lines=[old,'ring new=(0,rr),(ss,ff,zz),dp;short=0;option(redSB);','map phi=old,'+','.join(fmt(z)for z in vv)+';','ideal I=phi(oldI),zz*phi(oldP)-1;','print("SMALL_'+case.upper()+'_READY");','ideal G=std(I);','print("G_BEGIN");','for(int j=1;j<=size(G);j++){print(string(G[j]));}','print("G_END");','print("DIM="+string(dim(G)));','print("VDIM="+string(vdim(G)));','if(size(reduce(I,G))!=0){print("ERROR_ORIGINAL_REMAINDER");}','print("SMALL_'+case.upper()+'_DONE");','quit;'];Path('work/4507_discriminant_small_'+case+'.sing').write_text('\n'.join(lines)+'\n')
