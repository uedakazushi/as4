"""Whole nonzero-t curve: every rank-six candidate is in the explicit rational family up to frame symmetries."""
import json,itertools,math,hashlib
from pathlib import Path
import sympy as s
import verify_scalar_quarter_two_point_unbalanced_double_curve_linear_reduction as lin
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
from scalar_quarter_fixed_projection_kernel import PAIRS
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_unbalanced_double_curve_candidate_cover';t=lin.t;records=[]
# Necessary quadrics in the original seven-coordinate chart, over a polynomial ring including t.
extra='ideal TARGETS=16*v0^2-(3*v3+2*v4)^2,24*v0*v1-8*v1^2-7*v3^2-6*v3*v4,144*v2^2-7*v3^2-20*v3*v4-12*v4^2-16*v5^2,23*v2*v3+6*v2*v4+4*v0*v5-12*v1*v5;ideal RT=reduce(TARGETS,G);for(int k=1;k<=ncols(RT);k++){if(RT[k]!=0){ERROR("Globalquadtarget");}}'
script=lin.script.replace('print("CURVE_LAST_GLOBAL_QQ_LINEAR_REPLAY_PASS")',extra+'print("CURVE_COVER_GLOBAL_QUADS_QQ_PASS")');records.append(replay(script,'global_quadratic_targets_QQ',SLUG,'CURVE_COVER_GLOBAL_QUADS_QQ_PASS',timeout=90))
# d -> -d acts with these characters; it interchanges the two signs of 4p=+/-(3A+2B).
characters=[1,1,1,-1,-1,-1,-1]
for row,(i,j)in enumerate(PAIRS):
 for col in range(7):
  if lin.N7[row,col]:assert lin.sgn[i]*lin.sgn[j]==characters[col]
B=s.zeros(6,5)
for j in range(4):B[j,j]=1
B[4,0]=2;B[4,3]=-s.Rational(3,2);B[5,4]=1;Nplus=(lin.N6*B).applyfunc(s.cancel)
def chart(N,values,targets,name,marker):
 data=native_pfaffians(N,(t,),(t,));ctx=data['context'];tg=ctx.gens()[-1]
 def substitute(pp):
  dd={}
  for mon,co in pp.to_dict().items():
   factor=co;mm=list(map(int,mon))
   for j,value in values.items():factor*=value**mm[j];mm[j]=0
   if factor:dd[tuple(mm)]=dd.get(tuple(mm),0)+factor
  return ctx.from_dict(dd)
 def primitive(pp):
  if not pp:return pp
  dd=pp.to_dict();m=min(mon[-1]for mon in dd);qq=ctx.from_dict({tuple(map(int,mon[:-1]))+(int(mon[-1])-m,):co for mon,co in dd.items()});co=next(iter(qq.to_dict().values()));qq=qq/co;assert pp==co*tg**m*qq;return qq
 def fmt(pp):
  if not pp:return'0'
  den=math.lcm(*[int(co.denominator)for co in pp.to_dict().values()]);return str(pp*den)
 raw=[primitive(substitute(data['pfaffian'](tuple(range(6))+(j,k))))for j,k in itertools.combinations(range(6,12),2)];P=primitive(substitute(data['SS']));variables=['v'+str(j)for j in range(N.cols)if j not in values]+['t','h']
 script='ring curveCandidateCoverRing=0,('+','.join(variables)+'),dp;\nideal I='+','.join(fmt(pp)for pp in raw if pp)+',h*t*('+fmt(P)+')-1;\nideal G=slimgb(I);if(reduce(poly(1),G)!=1){ERROR("Propercontrol");}ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Originalsource");}}ideal TARGETS='+','.join(targets)+';ideal RT=reduce(TARGETS,G);for(int k=1;k<=ncols(RT);k++){if(RT[k]!=0){ERROR("Covertarget");}}print("'+marker+'");quit;\n'
 return replay(script,name,SLUG,marker,timeout=60)
# On p=0 the two signs q=+/-(A/2) can still be exchanged by d -> -d.
records.append(chart(Nplus,{0:0},['4*v1^2-v3^2','4*v4-7*v3*t'],'pzero_sign_choice_QQ','CURVE_PZERO_SIGN_CHOICE_QQ_PASS'))
# For p=1 the second factor 2q+A-6 vanishes only on the intersection with 2q-A=0.
B2=s.zeros(5,4);B2[0,0]=1;B2[1,0]=3;B2[1,2]=-s.Rational(1,2);B2[2,1]=1;B2[3,2]=1;B2[4,3]=1
records.append(chart((Nplus*B2).applyfunc(s.cancel),{0:1},['v2-3'],'second_branch_intersection_QQ','CURVE_SECOND_BRANCH_INTERSECTION_QQ_PASS'))
# Normalize A=2 on the first factor; p=0 is retained in this chart.
B1=s.zeros(5,4);B1[0,0]=1;B1[1,2]=s.Rational(1,2);B1[2,1]=1;B1[3,2]=1;B1[4,3]=1
records.append(chart((Nplus*B1).applyfunc(s.cancel),{2:2},['v1-v3+2*t','2*(v0+1)*v3-(3*v0+7)*t','(2*v3-3*t)^2+2*v0-2'],'A_two_rational_cover_QQ','CURVE_A_TWO_RATIONAL_COVER_QQ_PASS'))
# Exact rational reconstruction from the last three laws.
p,z=s.symbols('p z',real=True);rr=(3-p)*t/(2*(p+1));cc=(3*p+7)*t/(2*(p+1));assert s.cancel(cc-rr-2*t)==0
cubic=8*t*t-(1-p)*(p+1)**2;assert s.cancel(((2*cc-3*t)**2+2*p-2)*(p+1)**2-2*cubic)==0
pz=1-2*z*z;tz=z-z**3;assert s.cancel(cubic.subs({p:pz,t:tz}))==0;assert s.cancel(rr.subs({p:pz,t:tz})-z*(z*z+1)/2)==0;assert s.cancel(cc.subs({p:pz,t:tz})-z*(5-3*z*z)/2)==0
Dz=-((42*tz*tz-5)*2+(12*tz*tz-2)*(2*pz-3))/(24*tz);assert s.cancel(Dz-(1/(3*z)-3*z+5*z**3-2*z**5))==0
report={'status':'PASS','scope':'ENTIRE nonzero-t geometric maincurve. Every rank6cycliccandidate is equivalent,bytoprescalingandd-sign,to the rationalfamily t=z-z³. ASregularity/fullisomorphismsareseparate.',
 'strict_global_QQ':records,'normalizer_d_sign_characters_seven_coordinates':characters,'candidate_cover_argument':'Signquadratic permitsplusbranch B=2p-3A/2. qfactor givesq=A/2orq=3p-A/2. Onpunitnormalizep1:secondbranchforcesA3,henceintersection. Onp0 q²=A²/4;dsignselectsfirstbranch. A0impossible:forp1,qA2,globalquadandbilinearforcecontradiction-48=0;forp0 allcoordinatesvanish afterglobalquadsandCtarget. NormalizeA2,retainallp,obtain r-C+2t=0,2(p+1)C=(3p+7)t,(2C-3t)²=2(1-p). p+1unit since tunit. Setz=2t/(p+1);thenz²=(1-p)/2,t=z-z³ andallcoordinatesaretheexplicitfamily.',
 'parameter':'z!=0,z²!=1,3z²!=1 fornonzero-t rank6candidates','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['NoASregularityorfullisomorphismclassificationclaim.','Otherglobalstrataandindependentauditsremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS WHOLE_NONZERO_CURVE_RATIONAL_CANDIDATE_COVER',flush=True)
