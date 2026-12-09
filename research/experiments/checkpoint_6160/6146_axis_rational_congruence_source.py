from pathlib import Path
import json,gzip,itertools,functools,time,math,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
start=time.monotonic();family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));qd=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));lit=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_descent_literal.json.gz','rt'));a,b=lit['V_x_powers'],lit['V_t_powers'];frame=[5,1,0,3,2,4,5,2,1,1,0,3];alpha=[2*h%3 for h in frame];beta=[h%2 for h in frame];k=fmpq(sys.argv[1])if len(sys.argv)>1 else fmpq(-2);tau=(k+1)**2/k;label=sys.argv[2]if len(sys.argv)>2 else'xzero';prefix=sys.argv[3]if len(sys.argv)>3 else'work/6146_axis_full_rational_source'
ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12)));Z=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);params=fmpq_mpoly_ctx.get(('x','y','t'));old=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'));C=[[zero for _ in range(12)]for _ in range(12)];termchecks=0
for row,(i,j)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):
 value=zero
 for h,text in enumerate(row):
  for ex,c in fmpq_mpoly(text,params).to_dict().items():
   ip,jp,tp=map(int,ex);aa=alpha[i]+alpha[j]-ip-2*jp-int(a[h]);bb=tp+int(b[h])-beta[i]-beta[j];assert aa%3==0 and bb%2==0
   co=c*(k+2)**ip*(2*k+1)**jp*k**(aa//3)*tau**(bb//2);value+=co*Z[h];termchecks+=1
 C[i][j]=value;C[j][i]=-value
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
def primitive(p):
 if not p:return p
 p*=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));return p/math.gcd(*(abs(int(c))for c in p.to_dict().values()))
def descend_original_quadric(text):
 p=fmpq_mpoly(text,old);phase=None;value=zero
 for ex,c in p.to_dict().items():
  ip,jp,tp=map(int,ex[12:]);aa=ip-jp+sum(int(w)*int(e)for w,e in zip(a,ex[:12]));bb=tp+sum(int(w)*int(e)for w,e in zip(b,ex[:12]));ph=(aa%3,bb%2)
  if phase is None:phase=ph
  assert phase==ph
  co=c*(k+2)**ip*(2*k+1)**jp*k**(-(aa-ph[0])//3-jp)*tau**((bb-ph[1])//2)
  value+=ctx.from_dict({tuple(map(int,ex[:12])):co})
 return primitive(value)
Q=[descend_original_quadric(t)for t in qd['known_six_quadrics']+[z['quadric']for z in qd['records']]+[qd['reflected_quadric']]];allix=list(itertools.combinations(range(12),8));Phi=[primitive(pf(ix))for ix in allix];P=primitive(pf(tuple(range(6))));assert P
known=json.load(open('work/6141_axis_'+label+'_fibre.json'))
def proportional(p,q):
 if not p or not q:assert p==q;return
 e=next(iter(p.to_dict()));c=p.to_dict()[e];d=q.to_dict().get(e,0);assert d and p==q*(c/d),'RATIONAL_CONGRUENCE_AND_ORIGINAL_DESCENT_DISAGREE'
for p,t in zip(Q,known['quadrics']):proportional(p,fmpq_mpoly(t,ctx))
proportional(P,fmpq_mpoly(known['P'],ctx));spec=json.load(open('work/5875_double_surface_extra_Pf_selection.json'));selected=[tuple(range(6))+tuple(ij)for ij in itertools.combinations(range(6,12),2)]+[tuple(ix)for ix in spec['extra_Pf_subsets']]
for ix,t in zip(selected,known['original_Pf33']):proportional(primitive(pf(ix)),fmpq_mpoly(t,ctx))
report={'status':'PASS_EXACT_QQ_AXIS_ORIGINAL_C_RATIONAL_CONGRUENCE_AND_ALL495_PFAFFIANS_SOURCE_ONLY','k':str(k),'tau':str(tau),'row_r_exponents':alpha,'row_T_exponents':[-q for q in beta],'congruence':'Cprime_ij=r^(alpha_i+alpha_j)*T^(-beta_i-beta_j)*C_original_ij with V_h=r^(-a_h)*T^(b_h)*z_h','all_original_N_terms_divisibility_verified':termchecks,'congruence_C_upper':[str(C[i][j])for i,j in itertools.combinations(range(12),2)],'quadrics':list(map(str,Q)),'original_all495_Pf8':list(map(str,Phi)),'P':str(P),'all15Q_P_and33Pf_exact_proportional_to_independent_r_descent':True,'scope':'Sourceonly, no candidateclassification. Explicit diagonal congruence over r³=k and T²=tau at the displayed coefficients removes all roots from original C, row units nonzero. Thus rank/Punit preserved, all original Pf8 necessary. Fixed coefficient QQ computed BEFORE all Pf multiplication, no generic chart x-unit assumption and no L imposed.','seconds':time.monotonic()-start}
Path(prefix+'.json').write_text(json.dumps(report,indent=2)+'\n')
text='ring R=0,(zz,'+','.join('z'+str(i)for i in range(12))+'),dp;\noption(redSB);\nideal I='+',\n'.join(str(p)for p in Q+Phi if p)+',\n1-zz*('+str(P)+');\nideal G=slimgb(I);\nprint("RATIONAL_FULL_AXIS_495_SIZE");size(G);\nG;\nquit;\n';Path(prefix+'.sing').write_text(text)
print(report['status'],'Ntermchecks',termchecks,'Qterms',list(map(len,Q)),'Pfmax',max(map(len,Phi)),'Pterms',len(P),'seconds',report['seconds'],flush=True)
