from pathlib import Path
import json,hashlib,struct,subprocess,time
start=time.monotonic();positive=Path('work/6099_kplusone_positive.json');assert json.load(open(positive))['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS';controls=json.load(open('work/6097_curve_univariate_input_controls.json'));bad=controls['negative_control'];log=Path('work/6100_kplusone_negative_allrow.txt')
with log.open('w')as f:p=subprocess.run(['work/6099_curve_exact_integer_rows',bad['negative_path'],'work/6098_kplusone_originalL_reconstruction/coefficients.txt','work/6100_kplusone_negative', '4'],stdout=f,stderr=subprocess.STDOUT)
text=log.read_text();assert p.returncode!=0 and 'ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target=0 row='+str(bad['monomial_row'])in text,('NEGATIVE_CONTROL_NOT_REJECTED_AS_EXPECTED',p.returncode,text[-400:])
def records(path):
 data=Path(path).read_bytes();magic,n,nr,nt=struct.unpack_from('<IIII',data);assert magic==0x41533447 and nr==494 and nt==2;keys=list(struct.unpack_from('<'+'I'*(n+nt),data,16));pos=16+4*(n+nt)+8*n;result={}
 for key in keys:
  start=pos;nn=struct.unpack_from('<I',data,pos)[0];pos+=4
  for _ in range(nn):
   pos+=8;count=struct.unpack_from('<I',data,pos)[0];pos+=4
   for _ in range(count):_,length=struct.unpack_from('<II',data,pos);pos+=8+length
  result[key]=data[start:pos]
 assert pos==len(data);return data,result
old,oldrows=records('work/double_generic_necessity_exact_replay/fresh_basis300.bin');parent=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_three_linear_necessity.json'));assert hashlib.sha256(old).hexdigest()==parent['basis300_sha256'];new,newrows=records('work/6096_kplusone_basis293_raw.bin');assert len(newrows)==295 and all(oldrows[key]==v for key,v in newrows.items())
assert hashlib.sha256(Path('work/6100_kplusone_negative.target0.literal.json.gz').read_bytes()).hexdigest()==hashlib.sha256(Path('work/6099_kplusone_positive.target0.literal.json.gz').read_bytes()).hexdigest()
report={'status':'PASS_UNSELECTED_TARGET_ROW_CORRUPTION_REJECTED_AND_EXACT_PARENT300_SOURCE_BINDING','negative_exit_code':p.returncode,'rejected_target_row':bad['monomial_row'],'negative_changed_only_unselected_target_row':True,'same_proposal_and_same_target0_integer_literal_as_positive':True,'all295_raw_column_records_equal_parent_verified_basis300':True,'parent_basis300_sha256':parent['basis300_sha256'],'new_basis293_raw_sha256':hashlib.sha256(new).hexdigest(),'positive_all494_report_sha256':hashlib.sha256(positive.read_bytes()).hexdigest(),'seconds':time.monotonic()-start,'scope':'Positiveboth494integeridentitiespassed; corruptunselectedtargetrowrejected. New293sourceisexactbyte-subsetofpinnedparentfreshbasis300, no unverifiednewsourcecolumns.'};Path('work/6100_negative_and_source_binding.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
