from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'),ordering='lex');ac=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'),ordering='lex');ctx=fmpq_mpoly_ctx.get(('H','k','w','s','z'),ordering='lex');H,k,w,s,z=ctx.gens();zero=ctx.constant(0)
def convert(q,aux=False,hshift=0,tshift=0):
 terms=[]
 for ex,c in q.to_dict().items():
  if aux:ha,sa,fa,xa,ya,ta=ex
  else:sa,fa,ha,ya,ta=ex;xa=0
  eh=ha+ya+fa-xa+hshift;et=ta-fa+tshift;assert eh%3==0 and et%2==0,(ex,eh,et)
  terms.append((eh//3,et//2,c*ctx.constant(1)*s**sa*z**fa*(1+k*H)**xa*(1+k)**ya))
 dh=max(0,-min(a for a,b,q in terms));dw=max(0,-min(b for a,b,q in terms));out=sum((q*H**(a+dh)*w**(b+dw)for a,b,q in terms),zero);return out,H**dh*w**dw
conics=[]
for j,power in enumerate([2,3]):
 num,den=convert(fmpq_mpoly(D['quadrics'][j],qc),hshift=-power,tshift=2);assert den==1;conics.append(num)
Delta,dd=convert(fmpq_mpoly(D['auxiliary_denominator'],ac),aux=True,hshift=-1);assert dd==1;A=(1+k)*(1+k*H)-w+1;assert Delta==-H*A*(k+2)/30
U,Ud=convert(fmpq_mpoly(D['auxiliary_numerators'][0],ac),aux=True,hshift=-2);G,Gd=convert(fmpq_mpoly(D['auxiliary_numerators'][1],ac),aux=True,hshift=-1,tshift=1)
JA,JAd=convert(fmpq_mpoly(D['auxiliary_numerators'][2],ac),aux=True,tshift=1)
R={'status':'EXACT_ROTATION_QUOTIENT_CONIC_AND_AUXILIARY_DISCOVERY','variables':['H','k','w','s','z'],'meaning':'H=h^3,k=y/h-1,w=t^2,z=t*f/h','quadrics':[str(q)for q in conics],'quadric_terms':[len(q.to_dict())for q in conics],'Delta_over_h':str(Delta),'U_numerator':str(U),'U_extra_monomial_denominator':str(Ud),'G_numerator':str(G),'G_extra_monomial_denominator':str(Gd),'J_numerator':str(JA),'J_extra_monomial_denominator':str(JAd),'auxiliary_meaning':'U=uu/h=U_numerator/(U_extra_monomial_denominator*Delta_over_h); G=t*v7=G_numerator/(G_extra_monomial_denominator*Delta_over_h)','seconds':time.monotonic()-st};Path('work/3668_rotation_quotient_conics.json').write_text(json.dumps(R,indent=2)+'\n');print('ROTATION_CONICS',R['quadric_terms'],'degrees',[q.degrees()for q in conics],'auxden',Ud,Gd,time.monotonic()-st,flush=True)
