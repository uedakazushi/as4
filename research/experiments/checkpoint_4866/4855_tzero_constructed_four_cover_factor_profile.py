"""Exact two-variable factor profile for the existing constructed t0 cover.

This identifies possible chart/ramification divisors only. It does not prove
closed candidate exhaustion or AS sufficiency.
"""
from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();data=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));source=fmpq_mpoly_ctx.get(('hh','y','t','v4','v5'));ctx=fmpq_mpoly_ctx.get(('h','y'));h,y=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1)
def split(ss):
 d={}
 for (eh,ey,et,es,ef),co in fmpq_mpoly(ss,source).to_dict().items():
  if et:continue
  d.setdefault((int(es),int(ef)),{})[(int(eh),int(ey))]=co
 assert set(d)<={(2,0),(1,0),(0,2),(0,0)}
 return [ctx.from_dict(d.get(e,{}))for e in [(2,0),(1,0),(0,2),(0,0)]]
(a,b,c,d),(e,f,g,k)=map(split,data['quadrics']);assert not k
A=a*g-e*c;B=b*g-f*c;C=d*g;disc=B*B-4*A*C
sq=fmpq_mpoly_ctx.get(('h','y','s'));hs,ys,s=sq.gens();embed=lambda p:sq.from_dict({(int(i),int(j),0):co for (i,j),co in p.to_dict().items()});R=(embed(A)*s*s+embed(B)*s+embed(C)).resultant(embed(a)*s*s+embed(b)*s+embed(d),'s');R=ctx.from_dict({(int(i),int(j)):co for (i,j,z),co in R.to_dict().items()if not z})
# Clear the h denominator in the cubic discriminant at x=1/h+y*h-h^2.
X=one+y*h*h-h**3
DS=h*X*X*y*y-4*X**3-4*h**3*y**3+18*h*h*X*y-27*h**3
def factor(poly):
 if not poly:return {'zero':True}
 content,fs=poly.factor();return {'content':str(content),'factors':[{'polynomial':str(p),'multiplicity':int(n),'degrees':list(map(int,p.degrees()))}for p,n in fs]}
records={name:{'polynomial':str(poly),'factorization':factor(poly)}for name,poly in [('q1_s2',a),('q1_s',b),('q1_f2',c),('q1_constant',d),('q2_s2',e),('q2_s',f),('q2_f2',g),('eliminated_s2',A),('eliminated_s',B),('eliminated_constant',C),('s_quadratic_discriminant',disc),('f_zero_resultant',R),('cleared_cubic_discriminant',DS)]}
report={'status':'PASS_EXACT_FACTOR_PROFILE_OF_EXISTING_CONSTRUCTED_FOUR_COVER_TZERO_NOT_CLOSED_AS_PROOF','records':records,'closed_AS_sufficiency_proved':False,'closed_candidate_exhaustion_proved':False,'seconds':time.monotonic()-st};Path('work/4855_tzero_four_cover_exact_factor_profile.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
for name in ['eliminated_s2','s_quadratic_discriminant','f_zero_resultant','cleared_cubic_discriminant']:print(name,records[name]['factorization'],flush=True)
