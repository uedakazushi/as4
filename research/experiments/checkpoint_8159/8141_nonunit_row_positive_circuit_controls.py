"""A positive module certificate can eliminate a proper, nonunit row ideal."""
from pathlib import Path
import json, struct, gzip, hashlib, subprocess, sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
base='work/8141_nonunit_row'
X=k+7;Y=t+7
C={10:{16:X,64:X},20:{16:Y,256:Y},30:{16:X+Y,64:3*X,256:5*Y},40:{}}
scales=[S.Integer(1),t+1,X+Y]
for key,a in zip([6000,6001,6002],scales):
    C[key]={w:S.expand(a*(C[10].get(w,0)+2*C[20].get(w,0))) for w in [16,64,256]}
parent=base+'_input.bin.gz';ih=save(parent,matrix(C,4))
assert all(f.subs({k:-7,t:-7})!=0 for f in SF)
assert S.groebner([X,Y,X+Y],k,t).reduce(S.Integer(1))[1]==1
ops=[(1,40,{10:-S.Integer(1),20:-S.Integer(1),30:S.Integer(1)})]
for key,a in zip([6000,6001,6002],scales):
    ops.extend((3,key,{donor:a}) for donor in [20,30,40])
def circuit(operations,path):
    raw=struct.pack('<IIIII',0x41533457,31,21,4,3)+txt(ih)+struct.pack('<7I',*C)+struct.pack('<I',len(operations))
    for typ,key,weights in operations:
        raw+=struct.pack('<III',typ,key,len(weights))
        for donor,a in weights.items():
            q,P=S.Poly(a,k,t,domain='QQ').primitive()
            raw+=struct.pack('<I',donor)+item(0,P.as_expr(),q)
    raw+=struct.pack('<I',2**32-1)+txt('all_full_actual_targets_must_be_zero')
    return save(path,raw)
path=base+'_circuit.gz';ch=circuit(ops,path)
state={key:dict(v) for key,v in C.items()};checks=0
for typ,key,weights in ops:
    for w in [16,64,256]:
        state[key][w]=S.expand(state[key].get(w,0)-sum(a*state[donor].get(w,0) for donor,a in weights.items()));checks+=1
assert all(state[key][w]==0 for key in [6000,6001,6002] for w in [16,64,256])
assert state[40][16]==0 and state[40][64]==-2*X and state[40][256]==-4*Y
def run(args,ok=True):
    p=subprocess.run(args,capture_output=True,text=True,timeout=60)
    assert (p.returncode==0)==ok,(args,p.stdout,p.stderr)
    return p
run(['work/7988_codec',parent,base+'_small',ih])
assert json.load(open(base+'_small.json'))['known_unit_source_cells']==0
run(['work/7947_verify_full_target_R_linear_circuit',parent,path,base+'_full_R',ih,ch])
V=json.load(open(base+'_full_R.json'));assert V['all_full_original_targets_zero'] and V['original_word_rows']==3
bad=list(ops);bad[-1]=(3,6002,{40:2*scales[-1]});badpath=base+'_tampered_circuit.gz';bh=circuit(bad,badpath)
run(['work/7947_verify_full_target_R_linear_circuit',parent,badpath,base+'_tampered_full_R',ih,bh],ok=False)
assert not json.load(open(base+'_tampered_full_R.json'))['all_full_original_targets_zero']
report=dict(status='PASS_PROPER_NONUNIT_ROW_IDEAL_KERNEL_SOURCE_AND_POSITIVE_FULL_R_TARGET_CIRCUIT',ring='QQ[k,tau,S21^-1]',proper_row_ideal='(k+7,tau+7)',common_zero_retains_all_S21_units=True,actual_source_known_unit_cells=0,source_kernel_relation=[1,1,-1],elementary_source_updates=1,target_single_donor_updates=9,independent_full_coordinate_checks=checks,native_all_original_rows_all_three_targets_zero=True,fresh_SHA_tampered_target_coefficient_rejected=True,unknown_polynomial_inverse_used=False,large_AS4_operation_applied=False,formal_AS_claim_count_unchanged=791)
Path('work/8141_nonunit_row_positive_circuit_certificate.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report))
