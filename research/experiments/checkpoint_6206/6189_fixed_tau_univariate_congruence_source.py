from pathlib import Path
import json,gzip,itertools,functools,time,math,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
st=time.monotonic();tau=fmpq(sys.argv[1])if len(sys.argv)>1 else fmpq(4);prefix=sys.argv[2]if len(sys.argv)>2 else'work/6189_tau4_univariate_source';assert tau
family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));qd=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));lit=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_descent_literal.json.gz','rt'));a,b=lit['V_x_powers'],lit['V_t_powers'];frame=[5,1,0,3,2,4,5,2,1,1,0,3];alpha=[2*h%3 for h in frame];beta=[h%2 for h in frame]
ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('k',));Z=ctx.gens()[:12];k=ctx.gens()[-1];zero=ctx.constant(0);one=ctx.constant(1);pc=fmpq_mpoly_ctx.get(('x','y','t'));oc=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'))
raw=[];termchecks=0;minexp=0
for row,(i,j)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):
 terms=[]
 for h,text in enumerate(row):
  for ex,c in fmpq_mpoly(text,pc).to_dict().items():
   ip,jp,tp=map(int,ex);aa=alpha[i]+alpha[j]-ip-2*jp-int(a[h]);bb=tp+int(b[h])-beta[i]-beta[j];assert aa%3==bb%2==0;ek=aa//3;et=bb//2;minexp=min(minexp,ek);terms.append((h,c,ip,jp,ek,et));termchecks+=1
 raw.append((i,j,terms))
M=-minexp;C=[[zero]*12 for _ in range(12)]
for i,j,terms in raw:
 value=sum((c*(k+2)**ip*(2*k+1)**jp*k**(ek+M)*tau**et*Z[h]for h,c,ip,jp,ek,et in terms),zero);C[i][j]=value;C[j][i]=-value
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
removed=[]
def primitive(p):
 if not p:removed.append({'zero':True});return p
 D=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=D;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));power=min(int(ex[-1])for ex in p.monoms());p=ctx.from_dict({tuple(ex[:-1])+(int(ex[-1])-power,):c/g for ex,c in p.to_dict().items()});removed.append({'cleared_QQ_denominator':str(D),'integer_content':str(g),'removed_k_unit_power':power});return p
def originalQ(text):
 terms=[];phase=None;mk=0
 for ex,c in fmpq_mpoly(text,oc).to_dict().items():
  ip,jp,tp=map(int,ex[12:]);aa=ip-jp+sum(int(w)*int(e)for w,e in zip(a,ex[:12]));bb=tp+sum(int(w)*int(e)for w,e in zip(b,ex[:12]));ph=(aa%3,bb%2)
  if phase is None:phase=ph
  assert phase==ph;ek=-(aa-ph[0])//3-jp;et=(bb-ph[1])//2;mk=min(mk,ek);terms.append((ex[:12],c,ip,jp,ek,et))
 return primitive(sum((ctx.from_dict({tuple(ex)+(0,):c})*(k+2)**ip*(2*k+1)**jp*k**(ek-mk)*tau**et for ex,c,ip,jp,ek,et in terms),zero))
Q=[originalQ(t)for t in qd['known_six_quadrics']+[r['quadric']for r in qd['records']]+[qd['reflected_quadric']]]
Phi=[]
for j,ix in enumerate(itertools.combinations(range(12),8)):
 Phi.append(primitive(pf(ix)))
 if j%100==0:print('UNIVARIATE_ORIGINAL_PF_REGENERATED',j,'seconds',time.monotonic()-st,flush=True)
P=primitive(pf(tuple(range(6))));assert P
# Constant-fibre comparison is extra control; the source above is fresh.
knownpath='work/6185_k2_tau4_source.json'if tau==4 else'work/6183_k2_tau2_source.json';known=json.load(open(knownpath));qc=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12)));images=list(qc.gens())+[qc.constant(2)]
for p,t in zip(Q+Phi+[P],known['quadrics']+known['original_all495_Pf8']+[known['P']]):
 p=p.compose(*images);q=fmpq_mpoly(t,qc)
 if not p or not q:assert p==q;continue
 e=next(iter(q.to_dict()));ratio=p.to_dict().get(e,0)/q.to_dict()[e];assert ratio and p==ratio*q
out={'status':'PASS_EXACT_FIXED_TAU_ORIGINAL_UNIT_CONGRUENCE_AND_UNIVARIATE_ALL495_SOURCE_ONLY','tau':str(tau),'all228_original_term_divisibility_verified':termchecks,'common_C_k_unit_multiplier_power':M,'row_r_exponents':alpha,'row_T_exponents':[-v for v in beta],'congruence_C_upper':[str(C[i][j])for i,j in itertools.combinations(range(12),2)],'quadrics':list(map(str,Q)),'original_all495_Pf8':list(map(str,Phi)),'P':str(P),'removed_only_nonzero_QQ_constants_and_k_unit_powers':removed,'all_Q_P_Pf_k2_exact_proportional_to_independent_fixed_source':True,'scope':'Original12/noLassumed. Coefficientbase QQ[k,k^-1], fixednonzeroτ. Fresh228term exponents before Pf. Cscaled byk^M UNIT; ALL495computed before parameter specialization. No other parameter factors removed. Notcandidateclassification/exclusion; requireALLrowpositiveidentities+allclosedDcover.','seconds':time.monotonic()-st}
Path(prefix+'.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'tau',str(tau),'Qterms',list(map(len,Q)),'Pfmax',max(map(len,Phi)),'Pterms',len(P),'seconds',out['seconds'],flush=True)
