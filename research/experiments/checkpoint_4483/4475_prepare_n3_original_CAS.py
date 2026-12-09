from pathlib import Path
import json,sympy as S,itertools,functools,time
st=time.monotonic();d=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));qd=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));vs=S.symbols('v0:12');x,y,t=S.symbols('x y t');read=lambda z:S.sympify(z.replace('^','**'));
def sp(z):
 terms=[]
 for mon,c in S.Poly(S.expand(z),*vs).terms():
  out='('+str(c)+')'
  for var,e in zip(vs,mon):
   if e:out+='*'+(str(var)if e==1 else'('+str(var)+'^'+str(e)+')')
  terms.append(out)
 return '+'.join(terms)or'0'
base=['short=0;option(redSB);','matrix C[12][12];']
for row,(i,j)in zip(d['global_kernel_numerator'],itertools.combinations(range(12),2)):
 val=sum(read(z).subs({x:3,y:3,t:0})*vs[k]for k,z in enumerate(row));base+=['C['+str(i+1)+','+str(j+1)+']='+sp(val)+';','C['+str(j+1)+','+str(i+1)+']=-C['+str(i+1)+','+str(j+1)+'];']
@functools.cache
def pf(ix):
 if not ix:return '1'
 if len(ix)==2:return 'C['+str(ix[0]+1)+','+str(ix[1]+1)+']'
 terms=[]
 for j in range(1,len(ix)):terms.append(('+'if j%2 else'-')+'C['+str(ix[0]+1)+','+str(ix[j]+1)+']*('+pf(ix[1:j]+ix[j+1:])+')')
 name='p'+'_'.join(map(str,ix));base.append('poly '+name+'='+''.join(terms).lstrip('+')+';');return name
P=pf(tuple(range(6)));F=[pf(tuple(range(6))+tail)for tail in itertools.combinations(range(6,12),2)];Q=[sp(read(z).subs({x:3,y:3,t:0}))for z in qd['known_six_quadrics']+[r['quadric']for r in qd['records']]+[qd['reflected_quadric']]];L=[sp(sum(read(z).subs({x:3,y:3,t:0})*vs[k]for k,z in enumerate(row)))for row in d['linear_rows']]
for case,ls in [('ambient',[]),('threeL',L)]:
 lines=['ring r=0,('+','.join(map(str,vs))+',z),dp;']+base+['ideal I='+','.join(Q+F+ls+['z*'+P+'-1'])+';','print("N3_ORIGINAL_'+case+'_READY");','ideal G=std(I);','print("N3_G_BEGIN");','for(int jj=1;jj<=size(G);jj++){print(string(G[jj]));}','print("N3_G_END");','print("N3_DIM="+string(dim(G)));','print("N3_VDIM="+string(vdim(G)));','if(size(reduce(I,G))!=0){print("ERROR_SOURCE_REMAINDER");}','print("N3_ORIGINAL_'+case+'_DONE");','quit;'];p=Path('work/4475_n3_original_'+case+'.sing');p.write_text('\n'.join(lines)+'\n');print(case,p.stat().st_size,flush=True)
