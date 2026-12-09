from pathlib import Path
import json,gzip,math,time
start=time.monotonic();records=[]
for label,prefix in [('xzero','work/6153_axis_seven_linear_positive'),('yzero','work/6158_yzero_positive')]:
 report=json.load(open(prefix+'.json'));assert report['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'and(report['all_rows_checked'],report['targets'],report['source_functions_per_target'])==(1360,7,1126)
 for a in range(7):
  obj=json.load(gzip.open(prefix+'.target'+str(a)+'.literal.json.gz','rt'));D=int(obj['common_denominator']);N=list(map(int,obj['cleared_residual_source_numerators']));g=math.gcd(abs(D),*(abs(n)for n in N));assert g;d=D//g;ns=[n//g for n in N];assert d*g==D and all(n*g==old for n,old in zip(ns,N))
  if d<0:d=-d;ns=[-n for n in ns]
  out={'target_key':obj['target_key'],'common_denominator':str(d),'cleared_residual_source_numerators':list(map(str,ns)),'status':'POSITIVE_ALL1360_INTEGER_COMBINED_SOURCE_AND_FREE_PW_IDENTITY_NORMALIZED_BY_CONSTANT_UNIT','positive_report':prefix+'.json','scope':'LAST5sourcecoefficients multiplyfreePw, notvanishingoriginalsources. RearrangebeforederivingPunitlinears.'};dest=Path('work/6159_'+label+'_target'+str(a)+'_normalized_witness.json.gz')
  with gzip.GzipFile(str(dest),'wb',mtime=0)as f:f.write((json.dumps(out,indent=2)+'\n').encode())
  records.append({'fibre':label,'target_key':obj['target_key'],'path':str(dest),'bytes':dest.stat().st_size,'denominator_bits':d.bit_length(),'max_numerator_bits':max(abs(n).bit_length()for n in ns)})
Path('work/6159_axis_normalized_witness_manifest.json').write_text(json.dumps({'status':'PASS_BOTH_AXIS_14_NORMALIZED_ALL1360_SOURCE_WITNESSES','records':records,'seconds':time.monotonic()-start},indent=2)+'\n');print('PASS_BOTH_AXIS_14_NORMALIZED_ALL1360_SOURCE_WITNESSES','bytes',sum(r['bytes']for r in records),'seconds',time.monotonic()-start,flush=True)
