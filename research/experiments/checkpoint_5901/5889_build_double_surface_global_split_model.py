from pathlib import Path
import json,gzip,itertools,functools,time,sys
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code');from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
st=time.monotonic();family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));qd=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));lit=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_descent_literal.json.gz','rt'));old=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'));V=old.gens()[:12];zero=old.constant(0);one=old.constant(1);C=[[zero]*12 for i in range(12)]
for row,(i,j)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):C[i][j]=sum((fmpq_mpoly(p,old)*V[k]for k,p in enumerate(row)),zero);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
Q=[fmpq_mpoly(p,old)for p in qd['known_six_quadrics']+[r['quadric']for r in qd['records']]+[qd['reflected_quadric']]];Phi=[pf(tuple(range(6))+ij)for ij in itertools.combinations(range(6,12),2)];P=pf(tuple(range(6)));L=[sum((fmpq_mpoly(c,old)*V[j]for j,c in enumerate(row)),zero)for row in family['linear_rows']];a,b=lit['V_x_powers'],lit['V_t_powers'];cx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('k','tau'));Z=cx.gens()[:12];k,tau=cx.gens()[12:];z=cx.constant(0);cache={};metadata=[]
def descend(p):
 terms=[];phase=None
 for ex,c in p.to_dict().items():
  ip,jp,tp=map(int,ex[12:]);aa=ip-jp+sum(a[j]*int(ex[j])for j in range(12));bb=tp+sum(b[j]*int(ex[j])for j in range(12));pp=(aa%3,bb%2)
  if phase is None:phase=pp
  assert phase==pp;uk=-(aa-pp[0])//3-jp;ut=(bb-pp[1])//2;terms.append((ex[:12],ip,jp,uk,ut,c))
 M=max(0,-min(t[3]for t in terms));mt=min(t[4]for t in terms);out=z
 for ex,ip,jp,uk,ut,c in terms:
  key=(ip,jp,uk+M,ut-mt)
  if key not in cache:cache[key]=(k+2)**ip*(2*k+1)**jp*k**(uk+M)*tau**(ut-mt)
  out+=cx.from_dict({ex+(0,0):c})*cache[key]
 metadata.append({'removed_r_T_phases':[-phase[0],phase[1]],'removed_tau_power':mt,'cleared_k_power':M,'generator_r_weights':[-x for x in a]});return out
pols=[descend(p)for p in Q+Phi+[P]];lines=[descend(p)for p in L];ks,ts=S.symbols('k tau');F=GaussianMultivariateFunctionField(ks,ts);fc=F.context;fz,fo=F.zero,F.one
A=[]
for p in lines:
 row=[fc.constant(0)for i in range(12)]
 for ex,c in p.to_dict().items():assert sum(ex[:12])==1;j=next(i for i in range(12)if ex[i]);row[j]+=fc.from_dict({ex[12:]:c})
 A.append([GaussianMultivariateFraction(F,p,fc.constant(0),fc.constant(1),False)for p in row])
for row in A:row[7]-=2*row[0]
pv=[7,2,10];free=[j for j in range(12)if j not in pv]
for i,col in enumerate(pv):
 hit=next(j for j in range(i,3)if A[j][col]);A[i],A[hit]=A[hit],A[i];d=A[i][col];A[i]=[c/d for c in A[i]]
 for j in range(3):
  if i!=j and A[j][col]:a0=A[j][col];A[j]=[v-a0*w for v,w in zip(A[j],A[i])]
D=fc.constant(1)
for row in A:
 for c in row:assert not c.imag;D=D//D.gcd(c.den)*c.den
wc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));W=wc.gens()[:9];z=wc.constant(0)
def embed(p):return wc.from_dict({(0,)*9+ex:c for ex,c in p.to_dict().items()})
Dw=embed(D);images=[None]*12
for j,col in enumerate(free):images[col]=Dw*W[j]
for i,col in enumerate(pv):images[col]=-sum((embed(A[i][j].real*(D//A[i][j].den))*images[j]//Dw for j in free),z)
images[0]-=2*images[7]
assert all(not p.compose(*(images+list(wc.gens()[9:])))for p in lines);pc=fmpq_mpoly_ctx.get(('k','tau'));contents=[];restricted=[]
for p in pols:
 p=p.compose(*(images+list(wc.gens()[9:])));groups={}
 for ex,c in p.to_dict().items():groups.setdefault(ex[:9],{})[ex[9:]]=c
 g=pc.constant(0)
 for dd in groups.values():g=g.gcd(pc.from_dict(dd))
 contents.append(str(g))
 if g:p//=wc.from_dict({(0,)*9+ex:c for ex,c in g.to_dict().items()})
 restricted.append(p)
out={'status':'EXACT_DOUBLE_SURFACE_MODEL_CONDITIONAL_ON_THREE_CONSTRUCTION_LINEARS_NOT_ORIGINAL_EXHAUSTION','pivots':pv,'free':free,'descent_metadata':metadata,'embedding_common_denominator':str(D),'restricted12top_scaled':list(map(str,images)),'parameter_contents':contents,'quadrics':list(map(str,restricted[:15])),'border_Phi':list(map(str,restricted[15:30])),'P':str(restricted[30]),'seconds':time.monotonic()-st};Path('work/5889_double_surface_conditional_model.json').write_text(json.dumps(out,indent=2)+'\n')
for characteristic in[1009,0]:
 text='ring R=('+str(characteristic)+',k,tau),(zz,'+','.join('w'+str(i)for i in range(9))+'),dp;\noption(redSB);\nideal J='+',\n'.join(str(p)for p in restricted[:30]if p)+',\n1-zz*('+str(restricted[30])+');\nideal G=slimgb(J);\nsize(G);\nfor(int j=1;j<=size(G);j++){if(deg(G[j])<=1){print("LINEAR_"+string(j));G[j];}}\nquit;\n';Path('work/5889_double_surface_conditional_'+str(characteristic)+'.sing').write_text(text)
print(out['status'],'seconds',out['seconds'],'Qterms',[len(p)for p in restricted[:15]],'Phiterms',[len(p)for p in restricted[15:30]],flush=True)
