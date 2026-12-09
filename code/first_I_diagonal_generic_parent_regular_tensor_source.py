"""General kappa=i*k parent in a regular actual nil/e/othernil GL4 chart.

v+=(0,1,-1/u,0),e=(A,0,C,1). Dual rows(v+,v-,e,a)detxi.
Not the stopped legacy five-parameter kernel: use physical tensor
coefficient projections before solving. Native100/40000bit/100000terms/
1mproducts;120s/600s/2GiB. Generic chart only until pole audit.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));K=Field(*sp.symbols('n u A C k'));n,u,A,C,k=map(K,K.parameters);z,o=K.zero,K.one;ii=K('I');t=u+1/u;xi=u-1/u;prior=archive('certificates/first_I_diagonal_minus_i_global_regular_marker_GL4_and_all_closed_six_phase_source_atlas.json.gz')['fresh_two_global_marker_component_sources']['linear']['regular_marker_source']
 def dec(c):
  p=lambda a:K.context.from_dict({(int(m[0]),int(m[1]),0,0,0):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(c['real']),p(c['imag']),p(c['den'])))
 F=[[dec(c)for c in row]for row in prior['actual_descended_frame']];Cb=[[[dec(c)for c in row]for row in cc]for cc in prior['actual_C_coefficient_basis']];raw=[[dec(c)for c in row]for row in prior['original_global_phase_from_actual_C_phase']];H=[[z,o,-1/u,z],[z,o,-u,z],[A,z,C,o],[o,z,z,z]];G=[[o,z,1/xi,z],[z,o,z,1/xi],[z,o,z,-1/xi],[o,z,-1/xi,z]];HN=[[sum((H[i][j]*G[j][q]for j in range(4)),z)for q in range(4)]for i in range(4)];v,e=HN[0],HN[2];g=[sum((((1-ii*k)*v[a]*e[b]-(1+ii*k)*e[a]*v[b])*F[4*a+b][j]for a,b in itertools.product(range(4),repeat=2)),z)/ii for j in range(12)];assert all(not c.imag for c in g);M=[[sum((cc[a][b]*g[b]for b in range(12)if cc[a][b]and g[b]),z)for cc in Cb]for a in range(12)];FH=[[sum((HN[a][i]*HN[b][j]*F[4*i+j][q]for i,j in itertools.product(range(4),repeat=2)if HN[a][i]and HN[b][j]and F[4*i+j][q]),z)for q in range(12)]for a,b in itertools.product(range(4),repeat=2)];labels=[[[0,2,2,3],'real'],[[0,1,3,3],'imag'],[[0,3,2,3],'real'],[[0,3,3,3],'real'],[[0,1,3,3],'real'],[[0,1,2,1],'real']];R=[]
 for word,part in labels:
  a,b,c,d=word;row=[]
  for cc in Cb:
   v=sum((FH[4*a+b][i]*cc[i][j]*FH[4*c+d][j]for i,j in itertools.product(range(12),repeat=2)if FH[4*a+b][i]and cc[i][j]and FH[4*c+d][j]),z);row.append(K(GaussianMultivariateFraction(K.native,v.real if part=='real'else v.imag,K.native.polynomial_zero,v.den)))
  R.append(row)
 out={'status':'EXACT_GENERAL_PARENT_MATRIX_AND_ACTUAL_NIL_E_TENSOR_PROJECTIONS_NO_CLOSED_COVERAGE_YET','parameters':['n','u','A','C','k'],'n':encode(n),'t':encode(t),'u':encode(u),'kappa':'i*k','actual_original_dual_rows_H':[[encode(c)for c in row]for row in H],'actual_descended_dual_rows_HN':[[encode(c)for c in row]for row in HN],'actual_original_dual_det':'u-1/u','actual_C_basis':[[[encode(c)for c in row]for row in cc]for cc in Cb],'original_phase_from_actual_C_phase':[[encode(c)for c in row]for row in raw],'actual_parent_matrix':[[encode(c)for c in row]for row in M],'actual_tensor_projection_labels':labels,'actual_tensor_projections':[[encode(c)for c in row]for row in R],'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_generic_parent_regular_tensor_source.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run()
