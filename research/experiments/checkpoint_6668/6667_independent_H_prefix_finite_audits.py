from pathlib import Path
import json,subprocess,sys,time
started=time.monotonic();original=Path('work/6610_independent_H_prefix_finite_audit.py').read_text()
old="expected_units=['k','k-1','k+1','k+5','k-4','k-13','k^3+k^2+17*k+5'];assert meta['unit_factors']==expected_units"
new="expected_units=['k','k-1','k+1','k+5','k-4','k-13','k^3+k^2+17*k+5'];assert meta['unit_factors']in[expected_units,expected_units+['k+2','2*k+1']]"
assert old in original;original=original.replace(old,new).replace('[k,k-1,k+1,k+5,k-4,k-13,k**3+k*k+17*k+5]','[k,k-1,k+1,k+5,k-4,k-13,k**3+k*k+17*k+5,k+2,2*k+1]')
checker=Path('work/6667_general_H_independent_finite_audit.py');checker.write_text(original)
stages=[('work/6607_original_nine_H_allPf_B_source.bin','work/6634_full_H_inherit_258'),('work/6635_original_twelve_H_PL_source.bin','work/6636_original_twelve_H_unit_prefix'),('work/6636_original_twelve_H_unit_prefix_residual.bin','work/6638_original_twelve_H_unit_prefix_stage2'),('work/6638_original_twelve_H_unit_prefix_stage2_residual.bin','work/6641_original_twelve_H_open_chart_stage3'),('work/6641_original_twelve_H_open_chart_stage3_residual.bin','work/6646_original_twelve_H_open_chart_stage4'),('work/6646_original_twelve_H_open_chart_stage4_residual.bin','work/6654_original_twelve_H_open_chart_stage5')]
for label in ['minus_two','minus_half']:
 stages.extend([('work/6642_H_PL_'+label+'_source.bin','work/6643_H_PL_'+label+'_prefix'),('work/6643_H_PL_'+label+'_prefix_residual.bin','work/6649_H_PL_'+label+'_stage2')])
records=[]
for i,(source,prefix)in enumerate(stages):
 out='work/6667_independent_stage'+str(i)
 with open(out+'.txt','w')as f:p=subprocess.run([sys.executable,str(checker),source,prefix+'_residual.bin',prefix+'_pivots.txt',prefix+'_report.json',out,'3','1'],stdout=f,stderr=subprocess.STDOUT)
 assert p.returncode==0,(i,source,prefix,p.returncode)
 r=json.load(open(out+'.json'));records.append(dict(r,source=source,prefix=prefix));print('PASS_INDEPENDENT_H_FINITE_PREFIX_AUDIT_STAGE',i,r['unit_pivots'],r['seconds'],flush=True)
Path('work/6667_independent_H_prefix_finite_audits.json').write_text(json.dumps({'status':'PASS_ALL_TEN_INDEPENDENT_H_FINITE_ALL_COLUMN_AND_EXACT_TARGET_SCALE_AUDITS_NOT_CHAR0_PROOF','records':records,'seconds':time.monotonic()-started},indent=2)+'\n')
