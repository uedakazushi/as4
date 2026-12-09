from pathlib import Path
prefix=Path('work/3294_formIII_generic_field_GB.py').read_text().split('nn=native_pfaffians')[0];exec(compile(prefix,'original_polynomial_kernel','exec'))
from scalar_quarter_fixed_projection_kernel import PAIRS
from sympy.polys.matrices import DomainMatrix
meta=json.loads(Path('work/3323_formIII_double_parity_sparse.json').read_text());prim=json.loads(Path('work/3326_formIII_primitive_sparse_kernel.json').read_text());field=s.QQ.frac_field(ell)
def mat(strings):return s.Matrix([[s.sympify(c,locals={'ell':ell})for c in row]for row in strings])
def dm(A):return DomainMatrix.from_Matrix(A).convert_to(field)
def mm(A,B):return(dm(A)*dm(B)).to_Matrix()
Q=mat(meta['frame_Q']);Ei=mat(meta['compact_E_inverse']);cf=[s.sympify(c,locals={'ell':ell})for c in prim['column_contents']];rf=[s.sympify(c,locals={'ell':ell})for c in prim['frame_row_contents']];den=s.sympify(meta['kernel_denominator'],locals={'ell':ell});F=s.diag(*[1/c for c in rf])*Q;Map=mm(Ei,s.diag(*[1/c for c in cf]));NB=mm(N,Map);target=mat(prim['kernel_polynomial']);count=0
for k in range(12):
 C=s.zeros(12)
 for c,(i,j)in zip(NB[:,k],PAIRS):C[i,j]=c;C[j,i]=-c
 Cp=mm(mm(F,C),F.T)*den
 for r,(i,j)in enumerate(PAIRS):assert s.cancel(Cp[i,j]-target[r,k])==0;count+=1
assert F[:6,6:]==s.zeros(6)and F[6:,:6]==s.zeros(6);p_factor=s.factor(den**3*field.to_sympy(dm(F[:6,:6]).det()));assert s.cancel(p_factor+16*ell**6*(ell+1)**3)==0
rec={'status':'PASS_FULL792_PRIMITIVE_KERNEL_ORIGINAL_CONGRUENCE_AND_P_UNIT_FACTOR','full_kernel_coefficients_checked':count,'original_P_to_primitive_P_unit_factor':str(p_factor),'original_compact_map':[[str(c)for c in row]for row in Map.tolist()],'frame_F':[[str(c)for c in row]for row in F.tolist()],'common_C_scalar':str(s.factor(den)),'seconds':time.monotonic()-start};Path('work/3372_formIII_primitive_original_kernel_map.json').write_text(json.dumps(rec,indent=2,default=int)+'\n');print('FULL_ORIGINAL_PRIMITIVE_KERNEL_MAP_PASS',count,'Pfactor',p_factor,time.monotonic()-start,flush=True)
