"""Bounded univariate QQ(sqrt6)[r] actual-Pf module membership candidate."""
import itertools,json,time
from flint import fmpq,nmod_mat
from first_I_diagonal_quadratic_parent_rs_closed_field_matrix import build
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();d=build('t2_25over6');get=d['get_original_field_Pf_coefficient'];reduce=d['reduce_original_coefficient'];sel=json.load(open(ROOT/'work/quadratic_parent_rs_closed_t2_25over6_selector.json'));p=sel['p'];sv=sel['s_point'];rv=3;m4=[tuple(w.count(i)for i in range(7))for w in itertools.combinations_with_replacement(range(7),4)];indices=list(reversed(range(495)));rows=[]
 def ev(c):return int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)%p
 for i in indices:rows.append([(ev(a(rv))+sv*ev(b(rv)))%p for a,b in [get(i,m)for m in m4]])
 R,rank=nmod_mat(rows,p).transpose().rref();assert rank==118;other=[indices[next(j for j in range(495)if R[i,j])]for i in range(rank)];used=sorted({i for i,k in sel['actual_original_Pf_index_phase_multiplier_variables']}|set(other));assert len(m4)*len(used)<=2000000
 def text(pair):
  a,b=pair;return '('+str(a).replace('x','r')+')+s*('+str(b).replace('x','r')+')'
 A=[[text(get(i,m))for i in used]for m in m4];T=[[text(reduce(d['field_targets'][h].get(m,[])))for h in range(2)]for m in m4]
 program='ring R=(0,s),(r),dp;short=0;minpoly=s^2-98*s+1;matrix A[210]['+str(len(used))+']='+','.join(c for row in A for c in row)+';matrix T[210][2]='+','.join(c for row in T for c in row)+';poly q=(r*(r^2*s-1)*(r^2*s+1)*(r^2*s+3))^12;print("START_CLOSED_H_UNIT_MODULE");matrix W=lift(module(A),module(q*T));print("ACTUAL_ERROR");A*W-q*T;print("W_ENTRIES_BEGIN");int i;int j;for(i=1;i<=nrows(W);i++){for(j=1;j<=2;j++){print(W[i,j]);}};print("W_ENTRIES_END");quit;\n';path=ROOT/'work/quadratic_parent_closed_H_unit_module.sing';path.write_text(program)
 meta={'status':'CANDIDATE_INPUT_ONLY_NOT_A_MEMBERSHIP_PROOF','case':'t2_25over6','minimal_polynomial':[1,-98,1],'actual_original_Pf_indices':used,'actual_phase_monomials':list(map(list,m4)),'actual_unit_multiplier':'(r*(r2*s-1)*(r2*s+1)*(r2*s+3))^12','source_matrix_shape':[210,len(used)],'QQ_field_matrix_dimension':236,'input_r_degree_maximum':94,'program_bytes':path.stat().st_size,'seconds':time.monotonic()-st};(ROOT/'work/quadratic_parent_closed_H_unit_module_input.json').write_text(json.dumps(meta,indent=2)+'\n');print(meta,flush=True);return meta

if __name__=='__main__':run()
