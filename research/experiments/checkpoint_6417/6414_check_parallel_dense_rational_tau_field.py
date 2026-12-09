from pathlib import Path
import json,subprocess
exec(Path('work/6361_check_tau_weak_popov.py').read_text().split('def run(',1)[0])
def field(name,cols=None,ns=None,budget=10,source=None,wide=False,pivots=None):
 base=Path('work/6414_control_'+name)
 if source is None:source=Path(str(base)+'.bin');write(source,cols,ns,wide)
 cmd=['work/6414_parallel_dense_rational_tau_field_prefix',str(source),str(base),str(budget)]
 if pivots:cmd.append(str(pivots))
 with Path(str(base)+'.txt').open('w')as f:subprocess.run(cmd,check=True,stdout=f,stderr=subprocess.STDOUT)
 return json.load(open(str(base)+'_report.json')),Path(str(base)+'_residual.bin')
columns=[{4:k+7,64:k+8},{4:k+3,64:k+4},{4:one},{64:one}]
q,p=field('positive',columns,2);n,C=read(p);assert n==0 and all(not col for key,col in C)
q,rr=field('positive_replay',columns,2,pivots='work/6414_control_positive_pivots.txt');assert rr.read_bytes()==p.read_bytes()
F={4:k+7,64:k+8};q,good=field('one_source_positive',[F,F],1);q,bad=field('one_source_actual_row_mutation',[F,{4:k+8,64:k+8}],1);n,C=read(bad);assert n==0 and C[0][1]
q,p=field('unknown_original_tau_inverse',[{4:k+7},{4:one}],1);assert any(fmpq_mpoly(v,ctx)==k+7 for v in q['inverted_coefficient_k_polynomials']);n,C=read(p);assert n==0 and not C[0][1]
q,p=field('known_original_tau_factor',[{4:k-2},{4:one}],1);assert not q['inverted_coefficient_k_polynomials'];n,C=read(p);assert n==0 and not C[0][1]
F={4:k**300+2,64:k**301+3};q,p=field('wide_partial',[F,F],1,budget=0,wide=True);n,C=read(p);assert n==1 and C[0][1]==F
q,p=field('wide_resume',source=p);n,C=read(p);assert n==0 and not C[0][1]
report={'status':'PASS_RATIONAL_TAU_FIELD_GAUSSIAN_POSITIVE_ACTUAL_TARGET_ROW_MUTATION_NEGATIVE_UNKNOWN_POLE_LOGGING_KNOWN_ROOT_VOCABULARY_WIDE_RESUME','variable_map':'serialized k=original tau, serialized tau unused','checks':['generic field source rank2 targets zero','prescribed replay binary identical','one actual existing target row changed becomes nonzero','unknown original tau+7 source inverse logged','known original tau-2 uses explicit known factor','wide exponent301 snapshot and resume correct']}
Path('work/6414_control_rational_tau_field_controls.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
