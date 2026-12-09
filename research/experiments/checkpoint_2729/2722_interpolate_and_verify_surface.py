"""Weighted interpolation proposes a surface; exact original two-variable Pfaffians validate it."""
import sys,json,time,itertools
from pathlib import Path
from functools import lru_cache
import sympy as s
from flint import fmpq,fmpq_mpoly_ctx
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();x,r=s.symbols('x r',real=True);ats=[s.Integer(-1),s.Integer(1),s.Integer(-2),s.Integer(3),s.Integer(-3)];samples=[]
for at in ats:
 if at==-1:d=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_curve_generic_AS.json').read_text())
 else:d=json.loads(Path('work/2721_exact_family_r_'+str(at).replace('-','m')+'.json').read_text());assert d['status']=='ACTUAL_ORIGINAL_ALL15PF_RATIONAL_FIXED_R_FAMILY'
 samples.append([s.sympify(c,locals={'x':x})for c in d['u']])
den=[32*(x+r)**4*(x-r)**5,8*(x*x-r*r)**2,16*(x*x-r*r)**2,4*(x+r)**2*(x-r)**3,16*(x*x-r*r)**2,8*(x+r)**2*(x-r),16*(x+r)*(x-r)**2,32*(x*x-r*r),8*(x*x-r*r)**2,s.Integer(16),4*(x*x-r*r),s.Integer(1)]
degrees=[[13,10,7,4,1],[6,3,0],[7,4,1],[6,3,0],[6,3,0],[6,3,0],[6,3,0],[6,3,0],[6,3,0],[4,1],[4,1],[0]];nums=[];values=[]
for j in range(12):
 pp=[s.Poly(s.cancel(den[j].subs(r,at)*sample[j]),x,domain=s.QQ)for at,sample in zip(ats,samples)];assert all(p.degree()<=max(degrees[j])for p in pp);ans=s.Integer(0)
 for k in range(max(degrees[j])+1):
  exponents=[d-k for d in degrees[j]if d>=k];count=len(exponents);A=s.Matrix([[at**e for e in exponents]for at in ats]);b=s.Matrix([p.nth(k)for p in pp]);solution=A[:count,:].inv()*b[:count,:];assert A*solution==b;ans+=x**k*sum((co*r**e for co,e in zip(solution,exponents)),s.Integer(0))
 nums.append(s.expand(ans));values.append(s.cancel(ans/den[j]));print('WEIGHTED_SURFACE_COORDINATE_PROPOSAL',j,'terms',len(s.Poly(ans,x,r).terms()),flush=True)
xx,yy,u,w=s.symbols('x y u w',real=True);params=[xx,yy,u,w];chart=next(c for c in json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text())['charts']if c['chart']=='v_one');yvalue=(x*x-r*r)/4;N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({xx:x,yy:yvalue,u:1,w:0})for c in row]for row in chart['polynomial_kernel']]);D=den[0];scaled=[s.Poly(s.cancel(D*value),x,r,domain=s.QQ).as_expr()for value in values];ctx=fmpq_mpoly_ctx.get(('x','r'),ordering='lex');C=[[ctx.constant(0)for j in range(12)]for i in range(12)]
for c,(i,j)in zip(N*s.Matrix(scaled),PAIRS):pp=s.Poly(s.expand(c),x,r,domain=s.QQ);C[i][j]=ctx.from_dict({mon:fmpq(str(co))for mon,co in pp.terms()});C[j][i]=-C[i][j]
@lru_cache(None)
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),ctx.constant(0))
for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j)),('GlobalOriginalPfFailed',i,j)
xg,rg=ctx.gens();DP=32*(xg+rg)**4*(xg-rg)**5;F1=(xg+3*rg)*(xg*xg-rg*rg)-8;F2=(xg+rg)*(xg-rg)**2-8;expectednum=rg*rg*F1*F2**4;expectedden=32*(xg+rg)**5*(xg-rg)**6;assert pf(tuple(range(6)))*expectedden==DP**3*expectednum
old=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_y_generic_extra_AS_family.json').read_text());assert all(s.cancel(value.subs(x,0)-s.sympify(c,locals={'r':r}))==0 for value,c in zip(values,old['u']))
Path('work/2722_actual_two_parameter_surface.json').write_text(json.dumps({'status':'ACTUAL_TWO_PARAMETER_ORIGINAL15PF_AND_P_IDENTITY_PASS_NOT_AS_YET','parameter_y':'(x²-r²)/4','u':list(map(str,values)),'numerators':list(map(str,nums)),'denominators':list(map(str,den)),'original_P':'r²*((x+3r)*(x²-r²)-8)*((x+r)*(x-r)²-8)^4/[32*(x+r)^5*(x-r)^6]','full_original_border_Pfaffians_zero':15,'whole_x_zero_axis_matches_proved_B_r':True,'seconds':time.monotonic()-start,'scope':'Original polynomial identities, not interpolation inference. Cyclic/R and generic AS proof integration next; all-closed AS and full candidate coverage remain separate.'},indent=2)+'\n');print('ACTUAL_ORIGINAL_TWO_PARAMETER_SURFACE_PASS',time.monotonic()-start,flush=True)
