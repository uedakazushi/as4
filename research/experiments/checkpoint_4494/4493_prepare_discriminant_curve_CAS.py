from pathlib import Path
import json,sympy as S,itertools,functools,time,re
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));Qd=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));vs=S.symbols('v0:12');us=S.symbols('u0:9');x,y,t=S.symbols('x y t');read=lambda z:S.sympify(z.replace('^','**'))
def fmt(z,vars):
 out=[]
 for mon,c in S.Poly(S.expand(z),*vars).terms():
  term='('+re.sub(r'([a-zA-Z][a-zA-Z0-9_]*)\^(\d+)',r'(\1^\2)',str(c).replace('**','^'))+')'
  for v,e in zip(vars,mon):
   if e:term+='*('+str(v)+('^'+str(e)if e>1 else'')+')'
  out.append(term)
 return '+'.join(out)or'0'
L=S.Matrix([[read(c)for c in row]for row in D['linear_rows']]);G=S.zeros(12,3);G[0,0]=-S.Rational(1,2);G[7,0]=S.Rational(1,4);G[2,0]=x/2;G[2,1]=S.Rational(3,2);G[10,2]=1;E=S.eye(12)[:,[0,1,3,4,5,6,8,9,11]];B=(S.eye(12)-G*L)*E;assert L*G==S.eye(3);assert S.simplify(L*B)==S.zeros(3,9)
base=['ring old=(0,rr),('+','.join(map(str,vs))+'),dp;','short=0;option(redSB);','number x=rr^2+2/rr;number y=2*rr+1/(rr^2);number t=0;','matrix C[12][12];']
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 val=sum(read(c)*vs[k]for k,c in enumerate(row));base+=['C['+str(i+1)+','+str(j+1)+']='+fmt(val,vs)+';','C['+str(j+1)+','+str(i+1)+']=-C['+str(i+1)+','+str(j+1)+'];']
@functools.cache
def pf(ix):
 if not ix:return'1'
 if len(ix)==2:return'C['+str(ix[0]+1)+','+str(ix[1]+1)+']'
 terms=[('+'if j%2 else'-')+'C['+str(ix[0]+1)+','+str(ix[j]+1)+']*('+pf(ix[1:j]+ix[j+1:])+')'for j in range(1,len(ix))];name='p'+'_'.join(map(str,ix));base.append('poly '+name+'='+''.join(terms).lstrip('+')+';');return name
P=pf(tuple(range(6)));F=[pf(tuple(range(6))+tail)for tail in itertools.combinations(range(6,12),2)];Q=[fmt(read(z),vs)for z in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]];base+=['ideal oldI='+','.join(Q+F+[P+'-1'])+';','ring new=(0,rr),('+','.join(map(str,us))+'),dp;','short=0;option(redSB);','number x=rr^2+2/rr;number y=2*rr+1/(rr^2);number t=0;','map phi=old,'+','.join(fmt(z,us)for z in B*S.Matrix(us))+';','ideal I=phi(oldI);','print("DISCRIMINANT_QQ_R_ORIGINAL_SPLIT_READY");','ideal GG=std(I);','print("DISCRIMINANT_GB_BEGIN");','for(int jj=1;jj<=size(GG);jj++){print(string(GG[jj]));}','print("DISCRIMINANT_GB_END");','print("DISCRIMINANT_DIM="+string(dim(GG)));','print("DISCRIMINANT_VDIM="+string(vdim(GG)));','if(size(reduce(I,GG))!=0){print("ERROR_SOURCE_REMAINDER");}','print("DISCRIMINANT_QQ_R_DONE");','quit;'];Path('work/4493_discriminant_curve_QQr.sing').write_text('\n'.join(base)+'\n');print('BUILT',time.monotonic()-st)
