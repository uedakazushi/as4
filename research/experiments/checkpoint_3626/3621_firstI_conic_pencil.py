import json,time
from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));src=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'),ordering='lex');ctx=fmpq_mpoly_ctx.get(('hh','y','t','z'),ordering='lex');h,y,t,z=ctx.gens();zero=ctx.constant(0);qs=[fmpq_mpoly(q,src)for q in D['quadrics']];pairs={(2,0):(0,0),(1,1):(0,1),(0,2):(1,1),(1,0):(0,2),(0,1):(1,2),(0,0):(2,2)};M=[]
for q in qs:
 m=[[zero for j in range(3)]for i in range(3)]
 for ex,c in q.to_dict().items():
  i,j=pairs[ex[:2]];ex2=ex[2:]+(0,);term=ctx.from_dict({ex2:c if i==j else c/2});m[i][j]+=term
  if i!=j:m[j][i]+=term
 M.append(m)
N=[[M[1][i][j]+z*M[0][i][j]for j in range(3)]for i in range(3)];det=N[0][0]*(N[1][1]*N[2][2]-N[1][2]*N[2][1])-N[0][1]*(N[1][0]*N[2][2]-N[1][2]*N[2][0])+N[0][2]*(N[1][0]*N[2][1]-N[1][1]*N[2][0]);print('DET_READY',len(det.to_dict()),time.monotonic()-st,flush=True);unit,factors=det.factor();print('FACTORED',str(unit),[(len(a.to_dict()),a.degrees(),int(k))for a,k in factors],time.monotonic()-st,flush=True);out={'status':'EXACT_QQ_FACTOR_DISCOVERY_NOT_YET_THEOREM','unit':str(unit),'factors':[{'polynomial':str(a),'exponent':int(k),'degrees':a.degrees()}for a,k in factors],'seconds':time.monotonic()-st};Path('work/3621_conic_pencil_factorization.json').write_text(json.dumps(out,indent=2,default=int)+'\n');print(out,flush=True)
