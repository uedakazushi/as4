from pathlib import Path
import json,sys,time,itertools,math
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx
sys.path.insert(0,'code');from first_I_double_cubic_point_exclusion import build_double_cubic_point_model
st=time.monotonic();m=build_double_cubic_point_model('.');at=fmpq(81,8);L=[[fmpq_poly([fmpq(c)for c in p])(at)for p in row]for row in json.load(open('work/5760_regular_five_linear_space.json'))['polynomial_rows']];LR,lr=fmpq_mat(L).rref();assert lr==5;pv=[next(j for j in range(12)if LR[i,j])for i in range(5)];free=[j for j in range(12)if j not in pv];cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(7)));W=cx.gens();z=cx.constant(0);images=[None]*12
for j,k in enumerate(free):images[k]=W[j]
for i,k in enumerate(pv):images[k]=-sum((LR[i,j]*images[j]for j in free),z)
ixs=[i for i,ix in enumerate(itertools.combinations(range(12),8))if set(range(6))<=set(ix)];raw=m['normalized_Q']+[m['normalized_sources'][1170+i]for i in ixs]+[m['normalized_P']];pols=[]
for p in raw:
 q=p.compose(*(images+[cx.constant(at)]))
 if q:
  den=math.lcm(*(int(c.denominator)for c in q.to_dict().values()));q*=den;cont=math.gcd(*(abs(int(c))for c in q.to_dict().values()));q/=cont
 pols.append(q)
source=[str(q)for q in pols[:-1]if q];P=str(pols[-1]);assert pols[-1]
for characteristic in [1009,0]:
 text='ring R='+str(characteristic)+',(zz,'+','.join('w'+str(i)for i in range(7))+'),dp;\noption(redSB);\nideal J='+',\n'.join(source)+',\n1-zz*('+P+');\nideal G=slimgb(J);\nsize(G);\nG;\n'
 if characteristic==0:text+='if(size(G)==1 && G[1]==1){matrix L=lift(J,ideal(1));for(int j=1;j<=size(J);j++){print("COEF_BEGIN_"+string(j));print(L[j,1]);print("COEF_END_"+string(j));}}\n'
 text+='quit;\n';Path('work/5765_tau81over8_'+str(characteristic)+'.sing').write_text(text)
Path('work/5765_tau81over8_closed_model.json').write_text(json.dumps({'status':'EXACT_CLOSED_SOURCE_NOT_YET_CANDIDATE_CLASSIFICATION','tau':'81/8','fiveL_pivots':pv,'fiveL_free':free,'restricted12top':[str(q)for q in images],'source_polynomials':source,'P':P,'seconds':time.monotonic()-st},indent=2)+'\n');print('CLOSED_MODEL_READY','source',len(source),'Pterms',len(pols[-1]),time.monotonic()-st,flush=True)
