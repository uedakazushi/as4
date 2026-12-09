"""Known polynomial ranks and rejection controls for the exact log replayer."""
from pathlib import Path
import json,struct,subprocess,time

def verify_controls(binary,scratch):
 st=time.monotonic();scratch=Path(scratch);scratch.mkdir(parents=True,exist_ok=True);binary=Path(binary).resolve();records=[]
 # Two columns have determinant (x+1)(x+y+1)-y(y+1) != 0.
 # A third column is exactly the negative of the first. An optional fourth
 # has a new row with coefficient1, raising the rank from2 to3.
 for rank in [2,3]:
  columns={10:{0:{(1,0):2,(0,0):2},1:{(0,1):2}},11:{0:{(1,0):-2,(0,0):-2},1:{(0,1):-2}},12:{0:{(0,1):2,(0,0):2},1:{(1,0):2,(0,1):2,(0,0):2}}}
  if rank==3:columns[13]={2:{(0,0):1}}
  matrix=scratch/('rank'+str(rank)+'.bin')
  with matrix.open('wb')as f:
   f.write(struct.pack('<IIII',0x4153344B,0,len(columns),0))
   for key,col in columns.items():
    f.write(struct.pack('<II',key,len(col)))
    for row,d in col.items():
     f.write(struct.pack('<QI',row,len(d)))
     for (x,y),co in d.items():
      a=str(co).encode();f.write(struct.pack('<II',x|(y<<8),len(a)));f.write(a)
  operations='DUPLICATE\t11\t10\t-1\nROW\t0\t2\nROW\t1\t2\nPIVOT\t0\tx+1\nSOURCE\t10\nCOL\t12\tx^2+x*y+2*x-y^2+1\nPIVOT\t1\t1\nSOURCE\t12\n'
  if rank==3:operations+='PIVOT\t2\t1\nSOURCE\t13\n'
  op=scratch/('rank'+str(rank)+'_operations.txt');op.write_text(operations);report=scratch/('rank'+str(rank)+'_report.json')
  with (scratch/('rank'+str(rank)+'.txt')).open('w')as log:subprocess.run([str(binary),str(matrix),str(op),str(report)],stdout=log,stderr=subprocess.STDOUT,check=True)
  result=json.loads(report.read_text());assert result['status']=='PASS_EXACT_ALL_SOURCE_COLUMNS_ZERO_OPERATION_CERTIFICATE' and result['exact_generic_pivots']==rank and result['nonzero_residual_source_columns']==result['remaining_integer_terms']==0 and result['exact_duplicate_relations']==1 and result['exact_row_divisions']==2 and result['exact_column_divisions']==1;records.append(result)
  if rank==2:
   for name,bad in [('false_duplicate',operations.replace('11\t10\t-1','11\t10\t1')),('nonexact_column_division',operations.replace('x^2+x*y+2*x-y^2+1','x+2')),('wrong_pivot',operations.replace('PIVOT\t0\tx+1','PIVOT\t0\tx+2')),('zero_divisor',operations.replace('ROW\t0\t2','ROW\t0\t0'))]:
    badop=scratch/(name+'_operations.txt');badop.write_text(bad)
    with (scratch/(name+'.txt')).open('w')as log:failure=subprocess.run([str(binary),str(matrix),str(badop),str(scratch/(name+'_report.json'))],stdout=log,stderr=subprocess.STDOUT)
    assert failure.returncode!=0,('FALSE_CERTIFICATE_ACCEPTED',name)
   partial=scratch/'incomplete_operations.txt';partial.write_text('');partial_report=scratch/'incomplete_report.json'
   with (scratch/'incomplete.txt').open('w')as log:subprocess.run([str(binary),str(matrix),str(partial),str(partial_report)],stdout=log,stderr=subprocess.STDOUT,check=True)
   incomplete=json.loads(partial_report.read_text());assert incomplete['status']=='PASS_EXACT_PARTIAL_OPERATION_REPLAY_ONLY_NO_FULL_RANK_UPPER' and incomplete['nonzero_residual_source_columns']==3 and not incomplete['exact_generic_pivots']
   grouped='COL\t10\t2\nCOL\t11\t2\nCOL\t12\t2\n'+operations.replace('ROW\t0\t2\nROW\t1\t2\n','')
   for name,group_ops in [('distinct_columns',grouped),('repeated_column_serial_order','COL\t12\t-1\nCOL\t12\t-1\n'+grouped)]:
    group_file=scratch/(name+'_operations.txt');group_file.write_text(group_ops);group_report=scratch/(name+'_report.json')
    with (scratch/(name+'.txt')).open('w')as log:subprocess.run([str(binary),str(matrix),str(group_file),str(group_report)],stdout=log,stderr=subprocess.STDOUT,check=True)
    group_result=json.loads(group_report.read_text());assert group_result['status']=='PASS_EXACT_ALL_SOURCE_COLUMNS_ZERO_OPERATION_CERTIFICATE' and group_result['exact_generic_pivots']==2 and group_result['nonzero_residual_source_columns']==group_result['remaining_integer_terms']==0
 result={'status':'PASS_EXACT_RANK_REPLAYER_NONMONOMIAL_RANK2_RANK3_FOUR_FALSE_CERTIFICATES_REJECTED_AND_INCOMPLETE_NOT_FULL_PROOF','rank_controls':records,'rejected_controls':4,'column_batch_controls_checked':['three_distinct_columns','repeated_column_serial_order'],'incomplete_control':incomplete,'seconds':time.monotonic()-st};(scratch/'controls_verified.json').write_text(json.dumps(result,indent=2)+'\n');return result

if __name__=='__main__':
 import sys
 r=verify_controls(sys.argv[1],sys.argv[2]);print(r['status'],r['seconds'],flush=True)
