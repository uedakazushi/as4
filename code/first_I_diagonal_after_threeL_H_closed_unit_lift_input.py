"""Actual closed6t2=25 QQ[s]/(s2-98s+1)[r] P*ell/m unit-lift candidate."""
import argparse,itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT

def run(epsilon=1):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));Q=json.load(open(ROOT/'work/after_threeL_originalQ_cover_unit_primitive.json'));F=json.load(open(ROOT/'work/after_threeL_adapted_Pf15_P_unit_source.json'));sel=json.load(open(ROOT/'work/after_threeL_Q_Pf_rational_field_input.json'));c1=-98;powers=[(1,0),(0,1)]
 for b in range(2,101):a,c=powers[-1];powers.append((-c,a-c1*c))
 def red(row,triple=False):
  dd=[{},{}]
  for item in row:
   a,b,c=item if triple else(item[0][0],item[0][1],item[1]);assert 0<=a<=100 and 0<=b<=100;c=fmpq(c)
   for part in range(2):dd[part][a]=dd[part].get(a,fmpq(0))+c*powers[b][part]
  return tuple(fmpq_poly([dd[part].get(j,0)for j in range(max(dd[part],default=-1)+1)])for part in range(2))
 def add(A,B):return(A[0]+B[0],A[1]+B[1])
 def mul_y(A):
  a,b=A;k=fmpq(epsilon,10);return(k*(a-b),k*(a+(1-c1)*b))
 def text(A):return '('+str(A[0]).replace('x','r')+')+s*('+str(A[1]).replace('x','r')+')'
 m2=[tuple(v.count(i)for i in range(5))for v in itertools.combinations_with_replacement(range(5),2)];m4=[tuple(v.count(i)for i in range(5))for v in itertools.combinations_with_replacement(range(5),4)];index={m:i for i,m in enumerate(m4)};columns=[];labels=[]
 for i,row in enumerate(Q['actual_original15Q_polynomial_both_y_components']):
  q=[add(red(pair[0]),mul_y(red(pair[1])))for pair in row]
  for mon in m2:columns.append({index[tuple(a+b for a,b in zip(m,mon))]:value for m,value in zip(m2,q)if any(value)});labels.append(['Q',i,list(mon)])
 for i,row in enumerate(F['actual_unit_normalized_Pf_rows']):columns.append({index[tuple(m)]:red(co,True)for m,co in row});labels.append(['Pf',i])
 targets=[{},{}]
 for m,co in F['actual_unit_normalized_mainP']:
  for h,k in enumerate([3,4]):mon=tuple(a+int(j==k)for j,a in enumerate(m));targets[h][index[mon]]=red(co,True)
 eq=[index[tuple(m)]for m in sel['selected_phase_equations']];assert len(eq)==62;zz=(fmpq_poly([]),fmpq_poly([]));matrix=[[text(col.get(i,zz))for col in columns]for i in eq];T=[[text(tar.get(i,zz))for tar in targets]for i in eq];program='ring R=(0,s),(r),dp;short=0;minpoly=s^2-98*s+1;matrix A[62][240]='+','.join(v for row in matrix for v in row)+';matrix T[62][2]='+','.join(v for row in T for v in row)+';poly U=(r*(r^2*s-1)*(r^2*s+3))^12;print("CLOSED_H_RECOGNITION_UNIT_LIFT_START");matrix W=lift(module(A),module(U*T));print("ACTUAL_ERROR");A*W-U*T;print("W_ENTRIES_BEGIN");int i;int j;for(i=1;i<=nrows(W);i++){for(j=1;j<=ncols(W);j++){print(W[i,j]);}};print("W_ENTRIES_END");quit;\n';tag='plus'if epsilon==1 else'minus';path=ROOT/f'work/after_threeL_closed_H_{tag}_unit_lift.sing';path.write_text(program);out={'status':'CLOSED_H_ORIGINAL_Q_PF_UNIT_LIFT_CANDIDATE_INPUT_ONLY','minimal_polynomial':[1,-98,1],'epsilon':epsilon,'actual_y_in_field':'epsilon*(s+1)/10','source_labels':labels,'selected_phase_monomials':[m4[i]for i in eq],'actual_unit_multiplier':'(r*(r2*s-1)*(r2*s+3))^12','matrix_shape':[62,240],'QQ_field_dimension':124,'maximum_source_r_degree':max(p.degree()for col in columns for pair in col.values()for p in pair),'target_after_unit_multiplier_r_degree_max':60+max(p.degree()for tar in targets for pair in tar.values()for p in pair),'program_bytes':len(program),'seconds':time.monotonic()-st};(ROOT/f'work/after_threeL_closed_H_{tag}_unit_lift_input.json').write_text(json.dumps(out,indent=2)+'\n');signal.alarm(0);assert time.monotonic()-st<600;print('CLOSED_H_RECOGNITION_INPUT',tag,len(program),'seconds',time.monotonic()-st,flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--epsilon',type=int,default=1);a=ap.parse_args();assert a.epsilon in[-1,1];run(a.epsilon)
