from pathlib import Path
import sympy as S,json,hashlib
k,t=S.symbols('k tau');C=[S.Matrix(v)for v in [(k,2,1,0),(k,3,0,1),(0,t-4,1,1),(0,t-4,k,2)]];a1=[k+5,-k-4,0,0];a2=[0,0,k+6,-k-5];B1=sum((a*v for a,v in zip(a1,C)),S.zeros(4,1));B2=sum((a*v for a,v in zip(a2,C)),S.zeros(4,1));B1=B1.applyfunc(S.expand);B2=B2.applyfunc(S.expand);assert B1[0]==k and B2[0]==0 and B2[1]==t-4
C+=[B1,S.zeros(4,1)];a1+=[0,0];a2+=[0,0];gamma1=k+5;gamma2=t+1;T=(C[2]+gamma1*B1+gamma2*B2).applyfunc(S.expand)
simp=lambda v:v.applyfunc(S.cancel)
def project(v):
 l1=S.cancel(v[0]/B1[0]);l2=S.cancel((v[1]-l1*B1[1])/B2[1]);out=simp(v-l1*B1-l2*B2);assert out[0]==out[1]==0;return out[2:,:],l1,l2
checks=0
for v in [*C,T]:
 out,l1,l2=project(v);first=simp(v-v[0]/B1[0]*B1);second=simp(first-first[1]/B2[1]*B2);assert out==second[2:,:];restored=simp(S.Matrix([0,0,*list(out)])+l1*B1+l2*B2);assert restored==v;checks+=4
reduced=[project(v)[0]for v in C];assert len(reduced)==6 and reduced[4]==S.zeros(2,1)and reduced[5]==S.zeros(2,1);assert simp(project(T)[0]-reduced[2])==S.zeros(2,1)
f=[0,0,1,0,0,0];E=T-sum((w*v for w,v in zip(f,C)),S.zeros(4,1));g1=S.cancel(E[0]/B1[0]);g2=S.cancel((E[1]-g1*B1[1])/B2[1]);assert S.cancel(g1-gamma1)==0 and S.cancel(g2-gamma2)==0;lift=[S.expand(w+g1*a+g2*b)for w,a,b in zip(f,a1,a2)];assert simp(sum((w*v for w,v in zip(lift,C)),S.zeros(4,1))-T)==S.zeros(4,1)
M=json.load(open('work/7492_exact_lazy259_block_projection_manifest.json'));assert M['full_logical_child_RAW_sha256']is None and not M['whole_second_child_stream_generated'];assert M['projection']['all_original_source_keys_retained'];assert M['physical_base_must_not_be_deleted'];assert M['target_rows']==[259]*3 and not M['all_targets_zero'];assert M['expression_sha256']==hashlib.sha256(json.dumps(M['projection'],sort_keys=True,separators=(',',':')).encode()).hexdigest()
r=dict(status='PASS_INDEPENDENT_SYMPY_TWO_KNOWN_UNIT_TRIANGULAR_BLOCK_ALL_VALUES_INVERSE_MEMBERSHIP_LIFT_NONUNIT_WEIGHTS_ZERO_COLUMNS_RETAINED_AND_ACTUAL_MANIFEST_HASH_SCOPE',symbolic_coordinate_inverse_checks=checks,all_original_source_keys_retained=6,updated_zero_sources_retained=2,nonunit_weights=['k+5','-k-4','k+6','-k-5'],explicit_membership_coefficients=[str(x)for x in lift],actual_manifest_expression_hash_verified=True,whole_child_RAW_hash_not_claimed=True,scope='Exact symbolic block-projection and membership-lift controls plus actual artifact contract. No classification claim.');Path('work/7492_triangular_lazy_projection_independent_controls.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
