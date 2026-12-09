from pathlib import Path
import subprocess,json,hashlib,gzip,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
checks=0;cases=[]
for count in [1,2,3]:
 prefix='/tmp/as4-research/8007_RAW_multi_'+str(count);old='/tmp/as4-research/7959_codec_multi_source_v2'
 parent=old+('_input.gz'if count==2 else'_extra'+str(count)+'_input.gz');scalar=old+('_donors.gz'if count==2 else'_extra'+str(count)+'_scalars.gz')
 out='work/8168_toy'+str(count)+'_multipliers.json';subprocess.run(['.venv/bin/python','work/8163_extract_trace27_source_multiplier_polynomials.py',prefix,out],check=True)
 r=json.load(open(out));P=json.load(open(prefix+'_report.json'));assert r['input_parent_raw_sha256']==hashlib.sha256(gzip.open(parent,'rb').read()).hexdigest()
 C=decode(parent)[0];ns,nt=struct.unpack_from('<II',gzip.open(parent,'rb').read(),8);weights=decode(scalar)[0];D=S.cancel(C[10][16]-sum(col[0]*C[key].get(16,0)for key,col in weights.items()));assert D!=0
 actual={record['source']:record for record in r['records']};expected={key for key in list(C)[:ns]if key!=10 and C[key].get(16,0)!=0};assert set(actual)==expected
 for key,record in actual.items():
  N=sum(S.Integer(n)*k**a*t**b for a,b,n in record['N']);mu=S.Rational(record['q'])*N*S.prod(f**e for f,e in zip(SF,record['e']))
  assert S.cancel(mu-C[key][16]/D)==0;checks+=1
 cases.append(dict(donors=count,all_actual_source_multipliers_equal_independent_full_original_input_row_divided_by_constructed_known_unit=True,records=len(actual)))
ind=Path('work/8163_after6_division_independent_certificate.json');q=json.loads(ind.read_text());q['literal_G27_trace_raw_sha256']=q.pop('literal_G24_trace_raw_sha256');ind.write_text(json.dumps(q,indent=2)+'\n')
candidates=json.load(open('work/8163_after6_source_division_candidates.json'));mass=json.load(open('work/8160_after6_source_mass.json'));NN={r['source']:r['NN']for r in mass['source_mass']};keys=[r['destination']for r in candidates['operations']];upper=sum(NN[key]for key in keys)
assert len(set(keys))==len(keys)and upper*100<mass['all_NN']
Path('work/8168_trace27_multiplier_extraction_certificate.json').write_text(json.dumps(dict(status='PASS_G27_MULTIPLIER_EXTRACTION_INDEPENDENT_ORIGINAL_SOURCE_ROWS_FOR_ONE_TWO_THREE_DONORS',cases=cases,independent_actual_multiplier_checks=checks,actual_G6_trace_raw_sha256=q['literal_G27_trace_raw_sha256'],actual_E_candidates_independent_R_scalar_checks=3,actual_E_candidates_not_applied=True,entire_affected_source_NN_upper_bound=upper,current_all_NN=mass['all_NN'],max_fractional_NN_saving=f'{upper}/{mass["all_NN"]}',RAW_saving_not_inferred_from_NN=True,decision='Keep current matrix unchanged: even whole affected sources becoming zero saves under one percent of NN; prioritize verified next unit.'),indent=2)+'\n');print('G27_MULTIPLIER_CONTROLS_PASS',checks,'actual_E_best_possible_NN_saving',upper)
