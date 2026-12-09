from pathlib import Path
import json,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
import sympy as S
st=time.monotonic();lit=json.load(open('work/5682_double_root_marked_quadrics.json'));row=next(v for v in lit['charts']if v['marker']=='simple_root');old=fmpq_mpoly_ctx.get(('r','t','v4','v5'));ctx=fmpq_mpoly_ctx.get(('r','t','l'));r,t,ell=ctx.gens();z=ctx.constant(0);mats=[]
for text in row['quadrics']:
    q=fmpq_mpoly(text.replace('**','^'),old);cs={}
    for (a,b,i,j),c in q.to_dict().items():
        assert i+j<=2;cs.setdefault((i,j),{})[(a,b,0)]=c
    co={ij:ctx.from_dict(dd)for ij,dd in cs.items()};A=[[z]*3 for _ in range(3)];A[0][0]=co.get((2,0),z);A[1][1]=co.get((0,2),z);A[2][2]=co.get((0,0),z);A[0][1]=A[1][0]=co.get((1,1),z)/2;A[0][2]=A[2][0]=co.get((1,0),z)/2;A[1][2]=A[2][1]=co.get((0,1),z)/2;mats.append(A)
M=[[ell*mats[0][i][j]+mats[1][i][j]for j in range(3)]for i in range(3)];a,b,c=M[0];_,d,e=M[1];_,_,f=M[2];det=a*d*f+2*b*c*e-a*e*e-d*c*c-f*b*b;print('PENCIL_DET_BUILT','terms',len(det),'degrees',det.degrees(),'seconds',time.monotonic()-st,flush=True)
try:unit,factors=det.factor();rows=[{'factor':str(q),'multiplicity':int(e),'lambda_degree':int(q.degrees()[2]),'terms':len(q)}for q,e in factors];back=ctx.constant(unit)
except AttributeError:
    rr,tt,ll=S.symbols('r t l');expr=S.sympify(str(det).replace('^','**'));unit,factors=S.factor_list(expr);rows=[{'factor':str(q),'multiplicity':int(e),'lambda_degree':int(S.Poly(q,ll).degree()),'terms':len(S.Poly(q,rr,tt,ll).terms())}for q,e in factors];back=ctx.constant(fmpq(str(unit)));factors=[(fmpq_mpoly(str(q).replace('**','^'),ctx),e)for q,e in factors]
for q,e in factors:back*=q**int(e)
assert back==det;print('EXACT_CONIC_PENCIL_FACTORS',[(v['lambda_degree'],v['multiplicity'],v['terms'])for v in rows],'seconds',time.monotonic()-st,flush=True)
Path('work/5702_simple_marked_conic_pencil.json').write_text(json.dumps({'status':'EXACT_CONIC_PENCIL_FACTORIZATION_DISCOVERY_NOT_GROWTH_PROOF','factors':rows,'source_conic_matrices':[[[str(c)for c in row]for row in A]for A in mats],'seconds':time.monotonic()-st},indent=2)+'\n')
