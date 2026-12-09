from pathlib import Path
import sys,json,functools,time
sys.path.insert(0,'code')
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
st=time.monotonic();hs,ys,ts=S.symbols('h y t');K=GaussianMultivariateFunctionField(hs,ys,ts);H,Y,T=K(hs),K(ys),K(ts);X=1/H+Y*H-H*H
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));pc=fmpq_mpoly_ctx.get(('v4','v5','hh','x','y','t'),ordering='lex')
@functools.cache
def mon(eh,ex,ey,et):return H**eh*X**ex*Y**ey*T**et
@functools.cache
def rat(co):return K(S.Rational(int(co.numerator),int(co.denominator)))
def linear(text):
 out=[K.zero]*3
 for es,co in fmpq_mpoly(text,pc).to_dict().items():
  a,b,eh,ex,ey,et=map(int,es);assert a+b<=1;j=0 if a else 1 if b else 2
  out[j]+=rat(co)*mon(eh,ex,ey,et)
 return out
def add(a,b):return[x+y for x,y in zip(a,b)]
def scale(a,c):return[x*c for x in a]
D=linear(ref['auxiliary_denominator']);assert not D[0]and not D[1];D=D[2]
aux=[scale(linear(s),1/D)for s in ref['auxiliary_numerators']];u,g,j=aux;sv=[K.one,K.zero,K.zero];fv=[K.zero,K.one,K.zero];wv=[K.zero,K.zero,K.one];V=[[K.zero]*3 for _ in range(12)]
V[4]=sv;V[5]=fv;V[7]=g;V[9]=j;V[11]=wv;V[1]=scale(add(add(scale(sv,Y-2*H),scale(fv,-T)),u),2*H);V[3]=add(scale(sv,Y-2*H),scale(u,-2));V[6]=add(scale(fv,T),scale(u,-1));V[8]=scale(u,H)
rows=[[linear(s)[2]for s in row]for row in ref['linear_rows']];assert rows[0][0]==X*Y-T*T+1
V[0]=scale([sum((rows[0][k]*V[k][a]for k in range(12)if k!=0),K.zero)for a in range(3)],-1/rows[0][0]);pv=add(V[0],scale(g,2));Z=add(scale(pv,T),scale(sv,4))
def enc(v):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
report={'status':'PASS_SOURCE_CONSTRUCTED_GENERAL_T_P_AND_PT4_LINEAR_FORMS','basis':['v4','v5','v11'],'p':list(map(enc,pv)),'pt_plus_4S':list(map(enc,Z)),'auxiliary_denominator':enc(D),'all_auxiliary_coordinate_names':ref['auxiliary_coordinates'],'seconds':time.monotonic()-st};Path('work/5495_general_constructed_p_linear_form.json').write_text(json.dumps(report,indent=2)+'\n')
for label,vs in [('p',pv),('Z',Z)]:
 for n,v in enumerate(vs):print(label,n,'numfactor',[(str(f),int(m))for f,m in v.real.factor()[1]],'denfactor',[(str(f),int(m))for f,m in v.den.factor()[1]],flush=True)
print('GENERAL_CONSTRUCTED_P_LINEAR_READY',time.monotonic()-st,flush=True)
