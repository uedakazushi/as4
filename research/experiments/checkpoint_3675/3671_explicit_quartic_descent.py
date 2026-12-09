from pathlib import Path
import json,time
source=Path('work/3670_reflection_quadratic_descent.py').read_text();exec(compile(source[:source.index('D0=scalar')],'exact_quadratic_coefficient_field','exec'));st=time.monotonic();eps=2*kk-DD
assert eps.conjugate()==-eps and eps*eps==Q2((d+2)**2-4*u)
def trim(a):
 while len(a)>1 and not a[-1]:a.pop()
 return a
def padd(a,b):return trim([(a[i]if i<len(a)else Q2(0))+(b[i]if i<len(b)else Q2(0))for i in range(max(len(a),len(b)))])
def pscale(a,c):return trim([q*c for q in a])
def pmul(a,b):
 z=[Q2(0)for _ in range(len(a)+len(b)-1)]
 for i,q in enumerate(a):
  for j,r in enumerate(b):z[i+j]=z[i+j]+q*r
 return trim(z)
sl=[eps,Q2(-1)];zl=[Q2(0),Q2(2)];trip=[]
for text in D['quadrics']:
 cs=coeffs(text);A=padd(padd(pscale(pmul(sl,sl),cs.get((2,0),Q2(0))),pscale(pmul(sl,zl),cs.get((1,1),Q2(0)))),pscale(pmul(zl,zl),cs.get((0,2),Q2(0))));B=padd(pscale(sl,cs.get((1,0),Q2(0))),pscale(zl,cs.get((0,1),Q2(0))));C=cs.get((0,0),Q2(0));trip.append((A,B,C))
A1,B1,C1=trip[0];A2,B2,C2=trip[1];assert C2==0
raw=padd(padd(pmul(pmul(B2,B2),A1),pscale(pmul(pmul(B2,B1),A2),Q2(-1))),pscale(pmul(A2,A2),C1));assert len(raw)==5 and raw[4]
monic=[q/raw[4]for q in raw];assert all(not q.b for q in monic)
a0,a1,a2=A2;b0,b1=B2;res=a2*b0*b0-a1*b0*b1+a0*b1*b1;assert res
R={'status':'EXACT_DESCENDED_PRIMITIVE_QUARTIC_DISCOVERY_PENDING_PROOF','coefficient_field':['u','d','w'],'primitive_element':'lambda=(2*k-d)*z/(2*s+z), k=y/h-1, z=t*f/h','monic_quartic_coefficients_ascending':[str(q.a)for q in monic],'coefficient_term_counts':[[len(q.a.numer),len(q.a.denom)]for q in monic],'raw_quartic_leading_coefficient_pair':raw[4].data(),'A2_coefficients_ascending':[q.data()for q in A2],'B2_coefficients_ascending':[q.data()for q in B2],'C1':C1.data(),'A2_B2_resultant_pair':res.data(),'all_normalized_coefficients_in_base':True,'seconds':time.monotonic()-st};Path('work/3671_explicit_quartic_report.json').write_text(json.dumps(R,indent=2)+'\n');print('EXPLICIT_QUARTIC_DESCENT_PASS',R['coefficient_term_counts'],time.monotonic()-st,flush=True)
