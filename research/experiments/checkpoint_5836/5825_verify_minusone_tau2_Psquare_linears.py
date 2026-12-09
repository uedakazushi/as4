from pathlib import Path
import json,re,gzip,time,itertools,math
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();data=json.load(open('work/5818_minusone_tau2_closed_model.json'));cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9)));Q=[fmpq_mpoly(p,cx)for p in data['source_polynomials'][:15]];Phi=[fmpq_mpoly(p,cx)for p in data['source_polynomials'][15:]];assert len(Q)==len(Phi)==15;P=fmpq_mpoly(data['P'],cx);top=[fmpq_mpoly(p,cx)for p in data['restricted12top']];text=Path('work/5821_minusone_tau2_QQ_GB.txt').read_text();lines=[re.search(r'G\['+str(i)+r'\]=(.*)',text)[1]for i in range(1,5)];targets=[fmpq_mpoly(p,cx)for p in lines];lift=Path('work/5823_minusone_tau2_homogeneous_linear_lifts.txt').read_text();assert'FINAL_POWER_2'in lift;co={}
for a,b,body in re.findall(r'COEF_BEGIN_(\d+)_(\d+)\s*(.*?)\s*COEF_END_\1_\2',lift,re.S):co[int(a)-1,int(b)-1]=re.sub(r'\s+','',body)
assert len(co)==120;zero=cx.constant(0);matrix=[[co[i,j]for j in range(4)]for i in range(30)]
for j in range(4):
 actual=sum((q*fmpq_mpoly(matrix[i][j],cx)for i,q in enumerate(Q+Phi)),zero);assert actual==P*P*targets[j];print('EXACT_MINUSONE_TAU2_PSQUARED_LINEAR',j,'PASS',time.monotonic()-st,flush=True)
with gzip.GzipFile('work/5825_minusone_tau2_Psquare_linear_witness.json.gz','wb',mtime=0)as f:f.write(json.dumps({'power':2,'targets':lines,'coefficients':matrix},separators=(',',':')).encode())
L=[]
for p in targets:
 row=[fmpq(0)]*9
 for ex,c in p.to_dict().items():assert sum(ex)==1;row[next(i for i in range(9)if ex[i])]=c
 L.append(row)
R,r=fmpq_mat(L).rref();assert r==4;piv=[next(j for j in range(9)if R[i,j])for i in range(4)];free=[j for j in range(9)if j not in piv];small=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(5)));W=small.gens();z=small.constant(0);sub=[None]*9
for j,k in enumerate(free):sub[k]=W[j]
for i,k in enumerate(piv):sub[k]=-sum((R[i,j]*sub[j]for j in free),z)
def primitive(p):
 if not p:return p
 den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));return p/g
qs=[primitive(p.compose(*sub))for p in Q];ps=[primitive(p.compose(*sub))for p in Phi];pp=primitive(P.compose(*sub));zz=[p.compose(*sub)for p in top];out={'status':'PASS_TAU2_FOUR_ORIGINAL_PSQUARED_LINEAR_NECESSITIES_ALL_COEFFICIENTS','free_dimension':5,'nine_coordinate_linear_forms':lines,'nine_coordinate_pivots':piv,'nine_coordinate_free':free,'quadrics':list(map(str,qs)),'border_Phi':list(map(str,ps)),'P':str(pp),'restricted12top':list(map(str,zz)),'seconds':time.monotonic()-st};Path('work/5825_minusone_tau2_reduced_model.json').write_text(json.dumps(out,indent=2)+'\n')
for characteristic in[0,1009]:
 source=[str(p)for p in qs+ps if p];s='ring R='+str(characteristic)+',(zz,'+','.join('w'+str(i)for i in range(5))+'),dp;\noption(redSB);\nideal J='+',\n'.join(source)+',\n1-zz*('+str(pp)+');\nideal G=slimgb(J);\nsize(G);\nG;\nquit;\n';Path('work/5825_minusone_tau2_reduced_'+str(characteristic)+'.sing').write_text(s)
print(out['status'],out['seconds'],flush=True)
