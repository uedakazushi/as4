from pathlib import Path
import sympy as S,json,time
st=time.monotonic();u,a,b=S.symbols('u a b');q=u*(u*u+a*u+b);X=u+a+b/u;Yfactor=1-b/u**2
assert S.cancel(q*Yfactor**2-X*(X*X-2*a*X+a*a-4*b))==0
assert S.cancel((b/u)+a+b/(b/u)-X)==0
assert S.cancel(-b/u**2*(1-b/(b/u)**2)-Yfactor)==0
# Standard E0(a=5,b=2) and its degree2 quotient.
assert 256*S.Rational((100-3*17)**3,17**2*(100-4*17))==S.Rational(941192,289)
# The fixed condition u=b/u and Y=-b*Y/u^2 forces Y=0;
# then u^2=b and u^2+a*u+b=0, hence a^2=4b, excluded.
report={'status':'PASS_EXACT_DEGREE2_ELLIPTIC_QUOTIENT_BY_ACTUAL_REFLECTION','source':'Y^2=u*(u^2+c*u+b)','actual_reflection':'(u,Y)->(b/u,-b*Y/u^2)','fixed_point_free_when':'b*(c^2-4*b)!=0; infinity and (0,0) exchanged','invariant_map':{'X':'u+c+b/u','Yprime':'Y*(1-b/u^2)'},'target':'Yprime^2=X*(X^2-2*c*X+c^2-4*b)','projection_parameter':'j_projection=u+b/u=X-c','standard_source':'y^2=x^3+5*x^2+2*x','standard_quotient':'y^2=x^3-10*x^2+17*x','quotient_j_invariant':'941192/289','source_j_invariant':'438976/17','seconds':time.monotonic()-st}
Path('work/4907_two_isogeny_quotient_exact_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
