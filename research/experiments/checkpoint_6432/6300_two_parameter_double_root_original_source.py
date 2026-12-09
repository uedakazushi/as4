from pathlib import Path
import json,gzip,itertools,functools,time,math
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));qd=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));lit=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_descent_literal.json.gz','rt'));a,b=lit['V_x_powers'],lit['V_t_powers'];frame=[5,1,0,3,2,4,5,2,1,1,0,3];alpha=[2*h%3 for h in frame];beta=[h%2 for h in frame]
ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('k','tau'));Z=ctx.gens()[:12];k,tau=ctx.gens()[12:];zero=ctx.constant(0);one=ctx.constant(1);pc=fmpq_mpoly_ctx.get(('x','y','t'));oc=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'));raw=[];termchecks=0;mk=mt=0
for row,(i,j)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):
 terms=[]
 for h,text in enumerate(row):
  for ex,c in fmpq_mpoly(text,pc).to_dict().items():
   ip,jp,tp=map(int,ex);aa=alpha[i]+alpha[j]-ip-2*jp-int(a[h]);bb=tp+int(b[h])-beta[i]-beta[j];assert aa%3==bb%2==0;ek=aa//3;et=bb//2;mk=min(mk,ek);mt=min(mt,et);terms.append((h,c,ip,jp,ek,et));termchecks+=1
 raw.append((i,j,terms))
assert termchecks==228;M,N=-mk,-mt;C=[[zero for _ in range(12)]for _ in range(12)]
for i,j,terms in raw:
 C[i][j]=sum((c*(k+2)**ip*(2*k+1)**jp*k**(ek+M)*tau**(et+N)*Z[h]for h,c,ip,jp,ek,et in terms),zero);C[j][i]=-C[i][j]
print('TWO_PARAMETER_ORIGINAL_UNIT_CONGRUENCE_ALL228',M,N,'maxentryterms',max(len(C[i][j])for i,j in itertools.combinations(range(12),2)),'seconds',time.monotonic()-st,flush=True)
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
removed=[]
def primitive(p):
 if not p:removed.append({'zero':True});return p
 D=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=D;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));ek=min(int(ex[12])for ex in p.monoms());et=min(int(ex[13])for ex in p.monoms());q=ctx.from_dict({tuple(map(int,ex[:12]))+(int(ex[12])-ek,int(ex[13])-et):c/g for ex,c in p.to_dict().items()});removed.append({'cleared_QQ_denominator':str(D),'integer_content':str(g),'removed_k_unit_power':ek,'removed_tau_unit_power':et});return q
qphases=[]
def originalQ(text):
 terms=[];phase=None;qmk=qmt=0
 for ex,c in fmpq_mpoly(text,oc).to_dict().items():
  ip,jp,tp=map(int,ex[12:]);aa=ip-jp+sum(int(w)*int(e)for w,e in zip(a,ex[:12]));bb=tp+sum(int(w)*int(e)for w,e in zip(b,ex[:12]));ph=(aa%3,bb%2)
  if phase is None:phase=ph
  assert phase==ph;ek=-(aa-ph[0])//3-jp;et=(bb-ph[1])//2;qmk=min(qmk,ek);qmt=min(qmt,et);terms.append((ex[:12],c,ip,jp,ek,et))
 qphases.append({'removed_r_T_unit_phase':phase,'cleared_k_unit_power':-qmk,'cleared_tau_unit_power':-qmt})
 return primitive(sum((ctx.from_dict({tuple(map(int,ex))+(0,0):c})*(k+2)**ip*(2*k+1)**jp*k**(ek-qmk)*tau**(et-qmt)for ex,c,ip,jp,ek,et in terms),zero))
Q=[originalQ(t)for t in qd['known_six_quadrics']+[r['quadric']for r in qd['records']]+[qd['reflected_quadric']]];Phi=[]
for j,ix in enumerate(itertools.combinations(range(12),8)):
 Phi.append(primitive(pf(ix)))
 if j%100==0:print('TWO_PARAMETER_ALL_ORIGINAL_PF',j,'maxterms',max(map(len,Phi)),'seconds',time.monotonic()-st,flush=True)
P=primitive(pf(tuple(range(6))));assert P
out={'status':'PASS_TWO_PARAMETER_ORIGINAL_DOUBLE_ROOT_UNIT_CONGRUENCE_Q15_AND_ALL495_SOURCE_ONLY_NOT_CLASSIFICATION','coefficient_base':'QQ[k,tau,k^-1,tau^-1],k=r³,tau=T²; originalglobalN/Punitrank6chart','all228_original_term_divisibility_verified':termchecks,'common_C_k_tau_unit_multiplier_powers':[M,N],'row_r_exponents':alpha,'row_T_exponents':[-v for v in beta],'original_Q_unit_phase_and_clearing':qphases,'congruence_C_upper':[str(C[i][j])for i,j in itertools.combinations(range(12),2)],'quadrics':list(map(str,Q)),'original_all495_Pf8':list(map(str,Phi)),'P':str(P),'removed_only_QQ_constants_and_k_tau_unit_powers':removed,'no_construction_L_assumed':True,'scope':'SOURCEONLY. Native228exponents/diagonalunitcongruence validALLκτunits beforeANYspecialization; nox/ydivision. ALL495computedonoriginal12. No necessarylinearcertificates/classification/growth claimed. Requires exactbindingtofixedτandfixedκτcontrols beforepermanentuse; allotherparametercontentsretained.','seconds':time.monotonic()-st}
Path('work/6300_two_parameter_double_root_original_source.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'Qterms',list(map(len,Q)),'Pfmax',max(map(len,Phi)),'Pterms',len(P),'seconds',out['seconds'],flush=True)
