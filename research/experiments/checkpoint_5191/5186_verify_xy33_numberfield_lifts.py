from pathlib import Path
import sys,json,time,re,functools,gzip
sys.path.insert(0,'code')
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq,nmod_poly
from first_I_resonant_Szero_coefficient_restriction import sources_from_original
import sympy as S
st=time.monotonic();names=('z','A','B','C','D','j','p','f','aa');ctx=fmpq_mpoly_ctx.get(names);z,A,B,C,D,j,p,f,aa=ctx.gens();F=aa**6-382*aa**3+35937
xx=nmod_poly([0,1],23);ff=xx**6-382*xx**3+35937
assert pow(xx,23**6,ff)==xx
assert(pow(xx,23**3,ff)-xx).gcd(ff)==nmod_poly([1],23)
assert(pow(xx,23**2,ff)-xx).gcd(ff)==nmod_poly([1],23)
def red(q):return divmod(q,F)[1]
a=S.Symbol('aa');Fa=a**6-382*a**3+35937
@functools.cache
def number(expr):
 num,den=S.fraction(S.cancel(expr));q=S.rem(num*S.invert(den,Fa,a),Fa,a)
 return fmpq_mpoly(str(q).replace('**','^'),ctx)
y=number((-a**5+382*a*a)/1089);sy=S.sympify(str(y).replace('^','**'));sh=(sy**2-7*a)/(a*a-7*sy)
H=number(sh);vd=number(1/(2*(sh+sy)));vc=number(-1/(2*sh*(sh+sy)));sq=number(sh/(16*(sh+sy)**2));invh=number(1/sh);invh2=red(invh*invh)
sourcectx=fmpq_mpoly_ctx.get(('A','B','C','D','f','j','p','w','x','y'));source,PP=sources_from_original('.',sourcectx)
images=[A,B,C,D,f,j,p,ctx.constant(1),aa,y]
fresh=[red(q.compose(*images))for q in source[:30]];P=red(PP.compose(*images));assert red(source[-1].compose(*images))==ctx.constant(0)
raw=Path('work/5135_Szero_Gamma_full_Q15_15Pf_satP.in').read_text().splitlines();polys='\n'.join(raw[2:]).split(',');old=fmpq_mpoly_ctx.get(('A','B','C','D','f','j','p','x','y'));im=[A,B,C,D,f,j,p,aa,y]
I=[red(fmpq_mpoly(q.strip(),old).compose(*im))for q in polys[:30]];Pn=red(fmpq_mpoly(polys[-1].strip(),old).compose(*im));assert Pn==8*P
from first_I_resonant_Szero_V11zero_exclusion import rational_unit_multiple
scalars=[rational_unit_multiple(q,qq)for q,qq in zip(I,fresh)];I.append(z*Pn-1)
J=[A-2*vd,B-2*vc,C-vc,D-vd,j-f*invh2,p-2*f*invh,f*f-sq]
lines=Path('work/5185_xy33_numberfield_model.stdout').read_text().splitlines();records=[line.split(' ',3)for line in lines if line.startswith('COEF ')];assert len(records)==7*31
co=[[ctx.constant(0)for _ in I]for _ in J]
for _,col,row,text in records:co[int(col)-1][int(row)-1]=fmpq_mpoly(text,ctx)
for k,(target,cc)in enumerate(zip(J,co)):
 total=red(sum((q*c for q,c in zip(I,cc)),ctx.constant(0)));assert total==red(target),k
 print('PASS_INDEPENDENT_QQ_NUMBERFIELD_MODEL_RELATION',k+1,time.monotonic()-st,flush=True)
# Verify converse source vanishing by literal substitution and f^2=sq.
def modmodel(q):
 out=red(q.compose(z,2*vd,2*vc,vc,vd,f*invh2,2*f*invh,f,aa))
 return red(divmod(out,f*f-sq)[1])
pm=modmodel(Pn);assert pm and all(es[:-1]==(0,)*8 for es in pm.to_dict())
s_pm=S.sympify(str(pm).replace('^','**'));invpm=number(1/s_pm);assert red(pm*invpm)==ctx.constant(1)
for q in I:
 qq=red(q.compose(invpm,A,B,C,D,j,p,f,aa));assert modmodel(qq)==ctx.constant(0)
assert red(sq*number(1/(sh/(16*(sh+sy)**2))))==ctx.constant(1)
print('PASS_ALL_31_REVERSE_SOURCE_EQUATIONS_AND_P_UNIT_AND_ETALE',time.monotonic()-st,flush=True)
out={'status':'PASS_EXACT_XY33_SZERO_PUNIT_FIBER_EQUALS_ETAlE_QUADRATIC_MODEL','variables':names,'minpoly':str(F),'irreducible_mod23_Rabin':True,'sources':[str(q)for q in I],'P':str(P),'targets':[str(q)for q in J],'coefficients':[[str(q)for q in cc]for cc in co],'model':{'H':str(H),'D':str(vd),'C':str(vc),'f_square':str(sq),'H_inverse':str(invh),'P_normalized':str(pm),'P_normalized_inverse':str(invpm)},'fresh_source_QQ_unit_scales':[str(c)for c in scalars],'seconds':time.monotonic()-st}
with gzip.GzipFile('work/5186_xy33_fiber_exact_literals.json.gz','wb',mtime=0)as f:f.write((json.dumps(out,indent=2)+'\n').encode())
print(out['status'],out['seconds'],flush=True)
