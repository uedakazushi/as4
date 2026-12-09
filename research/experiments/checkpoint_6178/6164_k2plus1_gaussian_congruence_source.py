from pathlib import Path
import json,gzip,itertools,functools,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq,fmpq_poly
start=time.monotonic();family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));qd=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));lit=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_descent_literal.json.gz','rt'));a,b=lit['V_x_powers'],lit['V_t_powers'];frame=[5,1,0,3,2,4,5,2,1,1,0,3];alpha=[2*h%3 for h in frame];beta=[h%2 for h in frame];mod=fmpq_poly([1,0,1]);kk=fmpq_poly([0,1]);tau=fmpq(2)
ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('i',));Z=ctx.gens()[:12];zero=ctx.constant(0);one=ctx.constant(1);params=fmpq_mpoly_ctx.get(('x','y','t'));old=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'))
def coefficient(c,ip,jp,exk,ext):return(c*((kk+2)**ip)*((2*kk+1)**jp)*(kk**(exk%4))*tau**ext)%mod
def embed(c,mon):
 d={}
 for e,v in enumerate(c.coeffs()):
  if v:d[tuple(mon)+(e,)]=v
 return ctx.from_dict(d)
def reduce(p):
 d={}
 for ex,c in p.to_dict().items():
  key=tuple(map(int,ex[:12]))+(int(ex[12])%2,);d[key]=d.get(key,fmpq(0))+c*(-1)**((int(ex[12])//2)%2)
 return ctx.from_dict(d)
def primitive(p):
 if not p:return p
 p*=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));return p/math.gcd(*(abs(int(c))for c in p.to_dict().values()))
C=[[zero for _ in range(12)]for _ in range(12)];termchecks=0
for row,(i,j)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):
 value=zero
 for h,text in enumerate(row):
  for ex,c in fmpq_mpoly(text,params).to_dict().items():
   ip,jp,tp=map(int,ex);aa=alpha[i]+alpha[j]-ip-2*jp-int(a[h]);bb=tp+int(b[h])-beta[i]-beta[j];assert aa%3==0 and bb%2==0;co=coefficient(c,ip,jp,aa//3,bb//2);mon=[0]*12;mon[h]=1;value+=embed(co,mon);termchecks+=1
 C[i][j]=value;C[j][i]=-value
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*reduce(C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:]))for j in range(1,len(ix))),zero)
def original_quadric(text):
 p=fmpq_mpoly(text,old);phase=None;value=zero
 for ex,c in p.to_dict().items():
  ip,jp,tp=map(int,ex[12:]);aa=ip-jp+sum(int(w)*int(e)for w,e in zip(a,ex[:12]));bb=tp+sum(int(w)*int(e)for w,e in zip(b,ex[:12]));ph=(aa%3,bb%2)
  if phase is None:phase=ph
  assert phase==ph;co=coefficient(c,ip,jp,-(aa-ph[0])//3-jp,(bb-ph[1])//2);value+=embed(co,ex[:12])
 return primitive(value)
Q=[original_quadric(t)for t in qd['known_six_quadrics']+[z['quadric']for z in qd['records']]+[qd['reflected_quadric']]];allix=list(itertools.combinations(range(12),8));Phi=[primitive(pf(ix))for ix in allix];P=primitive(pf(tuple(range(6))));assert P
def groups(p):
 d={}
 for ex,c in p.to_dict().items():d.setdefault(tuple(map(int,ex[:12])),[fmpq(0),fmpq(0)])[int(ex[12])]+=c
 return d
def scalar(c):return embed(c,(0,)*12)
def proportional(p,q):
 if not p or not q:assert p==q;return
 gp,gq=groups(p),groups(q);mon=next(iter(gp));assert mon in gq;u=fmpq_poly(gp[mon]);v=fmpq_poly(gq[mon]);den=v[0]*v[0]+v[1]*v[1];assert den;ratio=(u*fmpq_poly([v[0]/den,-v[1]/den]))%mod;assert p==reduce(q*scalar(ratio)),'QQ_I_SOURCE_GAUGE_MISMATCH'
known=json.load(open('work/6120_k2plus1_unconditional_fibre.json'))
for p,t in zip(Q,known['quadrics']):proportional(p,fmpq_mpoly(t,ctx))
proportional(P,fmpq_mpoly(known['P'],ctx))
for p,t in zip(Phi,known['original_all495_Pf8']):proportional(p,fmpq_mpoly(t,ctx))
report={'status':'PASS_EXACT_QQ_I_ORIGINAL_C_UNIT_CONGRUENCE_AND_ALL495_PFAFFIANS_SOURCE_ONLY','coefficient_field':'QQ(i), i²=-1, k=i, tau=2; polynomial identities cover both embeddings k=+-i','row_r_exponents':alpha,'row_T_exponents':[-q for q in beta],'all_original_N_terms_divisibility_verified':termchecks,'congruence_C_upper':[str(C[i][j])for i,j in itertools.combinations(range(12),2)],'quadrics':list(map(str,Q)),'original_all495_Pf8':list(map(str,Phi)),'P':str(P),'all15Q_P_andALL495Pf_exact_proportional_to_independent_unconditional_r_descent':True,'scope':'Original12frame/noLassumed. Sourceonly, notcandidateclassification. Roots removed by sameexplicitunitcongruence asaxes; all495Pf8computednativelyoverQQ(i), reducei²=-1 aftereachmultiplication. Independentold6120comparisonisadditionalcontrol, notCASproof.','seconds':time.monotonic()-start}
Path('work/6164_k2plus1_gaussian_source.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'Nterms',termchecks,'Qterms',list(map(len,Q)),'Pfmax',max(map(len,Phi)),'Pterms',len(P),'seconds',report['seconds'],flush=True)
