from pathlib import Path
import json,itertools,functools,struct,math,time,sympy as S
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));Qd=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));ctx=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(9))+('rr','ri'));us=list(ctx.gens()[:9]);r,ri=ctx.gens()[-2:];z=ctx.constant(0);o=ctx.constant(1);X=r*r+2*ri;Y=2*r+ri*ri;pc=fmpq_mpoly_ctx.get(('x','y','t'))
def lr(p):
 dd={}
 for m,c in p.to_dict().items():
  e=int(m[9])-int(m[10]);mm=m[:9]+(max(e,0),max(-e,0));dd[mm]=dd.get(mm,fmpq(0))+c
 return ctx.from_dict(dd)
def co(ss):return lr(fmpq_mpoly(ss,pc).compose(X,Y,z))
free=[0,1,3,4,5,6,8,9,11];L=[[co(c)for c in row]for row in D['linear_rows']];ell=[sum((row[k]*us[j]for j,k in enumerate(free)),z)for row in L];V=[z]*12
for j,k in enumerate(free):V[k]=us[j]
V[0]+=ell[0]/2;V[7]=-ell[0]/4;V[2]=lr(-X*ell[0]/2-3*ell[1]/2);V[10]=-ell[2];assert all(not lr(sum((a*b for a,b in zip(row,V)),z))for row in L)
C=[[z]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 C[i][j]=lr(sum((co(ss)*V[k]for k,ss in enumerate(row)if ss!='0'),z));C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return o
 return lr(sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),z))
qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));Q=[lr(fmpq_mpoly(ss,qc).compose(*(V+[X,Y,z])))for ss in Qd['known_six_quadrics']+[a['quadric']for a in Qd['records']]+[Qd['reflected_quadric']]];sources=[lr(q*us[i]*us[j])for q in Q for i,j in itertools.combinations_with_replacement(range(9),2)];sources += [pf(ix)for ix in itertools.combinations(range(12),8)];P=pf(tuple(range(6)));print('FRESH_SOURCE1170_READY',time.monotonic()-st,flush=True)
M=json.load(open('work/4496_discriminant_constructed_branches.json'))['simple'];rr,sv,fv=S.symbols('rr v4 v5');U=list(map(S.sympify,M['coords']));U=[U[0]+2*U[7]]+[U[k]for k in free[1:]];svars=S.symbols('u0:9');targets=[];ls=[]
for j in [0,1,2,5,6,7]:
 exp=S.Poly(S.cancel(U[j]),sv,fv);val=svars[j]-exp.coeff_monomial(sv)*svars[3]-exp.coeff_monomial(fv)*svars[4]-exp.coeff_monomial(1)*svars[8];num,den=S.cancel(val).as_numer_denom();li=fmpq_mpoly(str(S.expand(num)).replace('**','^'),ctx);targets.append(lr(P*li));ls.append({'index':j,'polynomial':str(li),'cleared_denominator':str(den)})
cols=sources+targets;out=Path('work/4502_discriminant_M4.bin');scales=[]
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x4153344B,0,len(sources),len(targets)))
 for j,p in enumerate(cols):
  groups={};dd=p.to_dict();emin=min((int(m[9])-int(m[10])for m in dd),default=0);den=math.lcm(*(int(c.denominator)for c in dd.values()))if dd else 1
  for m,c in dd.items():
   row=sum(int(e)<<(4*k)for k,e in enumerate(m[:9]));groups.setdefault(row,[]).append((int(m[9])-int(m[10])-emin,int(c*den)))
  f.write(struct.pack('<II',j,len(groups)))
  for row,ts in sorted(groups.items()):
   f.write(struct.pack('<QI',row,len(ts)))
   for e,c in ts:
    assert e<256;ss=str(c).encode();f.write(struct.pack('<II',e,len(ss)));f.write(ss)
  scales.append({'r_power_removed':emin,'integer_denominator_multiplier':den})
report={'status':'FRESH_ORIGINAL_DISCRIMINANT_M4_SIX_PL_TARGETS_EXPORTED','source_count':len(sources),'linears':ls,'column_scales':scales,'seconds':time.monotonic()-st};Path('work/4502_discriminant_M4.json').write_text(json.dumps(report,indent=2)+'\n');print('EXPORTED',out.stat().st_size,time.monotonic()-st,flush=True)
