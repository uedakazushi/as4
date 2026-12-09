from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();data=json.load(open('work/4855_tzero_four_cover_exact_factor_profile.json'));ctx=fmpq_mpoly_ctx.get(('h','y'));h,y=ctx.gens();p=lambda name:fmpq_mpoly(data['records'][name]['polynomial'],ctx)
a,b,c,d=[p(name)for name in ['q1_s2','q1_s','q1_f2','q1_constant']];A,B,C=[p(name)for name in ['eliminated_s2','eliminated_s','eliminated_constant']];disc=p('s_quadratic_discriminant');R=p('f_zero_resultant');D3=2*h**3-h*h*y+1;T=h*h*(h+y)**2*D3**2;R4=h**4-4*h**3*y+3*h*h*y*y-6*h+2*y;F6=8*h**6-8*h**5*y+h**4*y*y+40*h**3-6*h*h*y+1
assert disc==T*T*R4
N1=(a*B-A*b)*T;N0=-(a*B-A*b)*B+2*A*(a*C-A*d);Den=2*A*A*c;common=N0.gcd(N1).gcd(Den);N0=N0//common;N1=N1//common;Den=Den//common
assert (N0*N0-R4*N1*N1)*(A*A*c*c)==R*Den*Den
def factor(poly):
 co,fs=poly.factor();return {'content':str(co),'factors':[{'polynomial':str(q),'multiplicity':int(e)}for q,e in fs]}
report={'status':'PASS_EXACT_BIRATIONAL_QUADRATIC_TOWER_OF_CONSTRUCTED_TZERO_FOUR_COVER_NOT_CLOSED_AS_PROOF','first_quadratic_radicand_R4':str(R4),'first_radical_z_definition':'z=(2*A*s+B)/T','T':str(T),'second_radical_relation':'f^2=(N0+N1*z)/Den','N0':str(N0),'N1':str(N1),'Den':str(Den),'factorizations':{name:factor(q)for name,q in [('N0',N0),('N1',N1),('Den',Den),('norm_numerator',N0*N0-R4*N1*N1)]},'F6':str(F6),'F6_rational_curve_identity':'F6=(h^2*y-4*h^3-3)^2-8*(h^3-1)^2','F6_rational_curve_identity_verified':F6==(h*h*y-4*h**3-3)**2-8*(h**3-1)**2,'closed_AS_sufficiency_proved':False,'closed_exhaustion_proved':False,'seconds':time.monotonic()-st};assert report['F6_rational_curve_identity_verified'];Path('work/4856_tzero_four_cover_quadratic_tower.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
for name,record in report['factorizations'].items():print(name,record,flush=True)
