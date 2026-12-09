"""Finite-index selection of a small exact QQ(r,y) source solve; candidate only."""
import itertools,json,time
from flint import fmpq,fmpq_mpoly_ctx,nmod_mat
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();Q=json.load(open(ROOT/'work/after_threeL_originalQ_cover_unit_primitive.json'));F=json.load(open(ROOT/'work/after_threeL_adapted_Pf15_P_unit_source.json'));C=fmpq_mpoly_ctx.get(('r','y'));z=C.constant(0);p=1009;m2=[tuple(w.count(i)for i in range(5))for w in itertools.combinations_with_replacement(range(5),2)];m4=[tuple(w.count(i)for i in range(5))for w in itertools.combinations_with_replacement(range(5),4)];index={m:j for j,m in enumerate(m4)}
 def frompair(pair):
  dd={}
  for part,row in enumerate(pair):
   for(a,b),co in row:dd[(a,2*b+part)]=fmpq(co)
  return C.from_dict(dd)
 def fromtriple(co):return C.from_dict({(a,2*b):fmpq(c)for a,b,c in co})
 columns=[];labels=[]
 for i,row in enumerate(Q['actual_original15Q_polynomial_both_y_components']):
  coeff=[frompair(pair)for pair in row]
  for weight in m2:
   columns.append({index[tuple(a+b for a,b in zip(mon,weight))]:v for mon,v in zip(m2,coeff)if v});labels.append(['Q',i,list(weight)])
 for i,row in enumerate(F['actual_unit_normalized_Pf_rows']):columns.append({index[tuple(m)]:fromtriple(co)for m,co in row});labels.append(['Pf',i])
 targets=[{},{}]
 for m,co in F['actual_unit_normalized_mainP']:
  for h,k in enumerate([3,4]):mon=tuple(a+int(j==k)for j,a in enumerate(m));targets[h][index[mon]]=fromtriple(co)
 def ev(poly,rv,yv):return sum(int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)*pow(rv,m[0],p)*pow(yv,m[1],p)for m,c in poly.to_dict().items())%p
 numeric=[[ev(col.get(i,z),2,2)for i in range(70)]for col in columns];R,rk=nmod_mat(numeric,p).transpose().rref();chosen=[next(j for j in range(240)if R[i,j])for i in range(rk)];assert rk==62;B,rank=nmod_mat([numeric[j]for j in chosen],p).rref();eq=[next(j for j in range(70)if B[i,j])for i in range(rank)];assert rank==62;support=set()
 for rv,yv in[(2,2),(3,2),(2,3)]:
  A=nmod_mat([[ev(columns[j].get(i,z),rv,yv)for j in chosen]for i in eq],p);T=nmod_mat([[ev(target.get(i,z),rv,yv)for target in targets]for i in eq],p)
  try:X=A.solve(T)
  except ZeroDivisionError:continue
  support.update(j for j in range(62)if any(X[j,h]for h in range(2)))
 active=[chosen[j]for j in sorted(support)];RR,rr=nmod_mat([numeric[j]for j in active],p).rref();eq=[next(j for j in range(70)if RR[i,j])for i in range(rr)];assert rr==len(active);N=len(active);assert N*N<=2000000;A=[[str(columns[j].get(i,z))for j in active]for i in eq];T=[[str(target.get(i,z))for target in targets]for i in eq]
 program='ring R=(0,r,y),(dummy),dp;short=0;matrix A['+str(N)+']['+str(N)+']='+','.join(v for row in A for v in row)+';matrix T['+str(N)+'][2]='+','.join(v for row in T for v in row)+';print("RATIONAL_FIELD_SMALL_RECOGNITION_START");matrix W=lift(module(A),module(T));print("ACTUAL_ERROR");A*W-T;print("W_ENTRIES_BEGIN");int i;int j;for(i=1;i<=nrows(W);i++){for(j=1;j<=2;j++){print(W[i,j]);}};print("W_ENTRIES_END");quit;\n';path=ROOT/'work/after_threeL_Q_Pf_rational_field.sing';path.write_text(program);meta={'status':'FINITE_INDEX_EXACT_RATIONAL_FIELD_MATRIX_CANDIDATE_INPUT_NOT_IDENTITY','p':p,'finite_guide_points':[[2,2],[3,2],[2,3]],'original_source_field_rank':62,'selected_source_columns':active,'selected_source_labels':[labels[j]for j in active],'selected_phase_equations':[list(m4[i])for i in eq],'dimension':N,'program_bytes':len(program),'parameter_degree_bounds':[max((int(poly.degrees()[j])for col in columns for poly in col.values()),default=-1)for j in range(2)],'seconds':time.monotonic()-st};(ROOT/'work/after_threeL_Q_Pf_rational_field_input.json').write_text(json.dumps(meta,indent=2)+'\n');print('RATIONAL_FIELD_RECOGNITION_INPUT',meta,flush=True)
if __name__=='__main__':run()
