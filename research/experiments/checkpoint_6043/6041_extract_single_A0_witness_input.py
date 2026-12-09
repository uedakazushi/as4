from pathlib import Path
import struct,json,hashlib,time
st=time.monotonic();source=Path('work/5896_conditional472_matrix.bin');data=source.read_bytes();magic,n,nr,nt=struct.unpack_from('<IIII',data);assert(magic,n,nr,nt)==(0x41533447,472,495,3);pos=16;keys=list(struct.unpack_from('<'+'I'*(n+nt),data,pos));pos+=4*(n+nt);minor=data[pos:pos+8*n];pos+=8*n;records=[]
for j in range(n+nt):
 start=pos;count=struct.unpack_from('<I',data,pos)[0];pos+=4
 for _ in range(count):
  row,terms=struct.unpack_from('<QI',data,pos);pos+=12
  for _ in range(terms):e,ln=struct.unpack_from('<II',data,pos);pos+=8+ln
 records.append(data[start:pos])
assert pos==len(data);assert keys[n]==2000 and keys[466:n]==list(range(2003,2009));out=Path('work/6041_single_A0_472source_all495rows.bin')
with out.open('wb')as f:
 f.write(struct.pack('<IIII',magic,n,nr,1));f.write(struct.pack('<'+'I'*(n+1),*(keys[:n+1])));f.write(minor)
 for record in records[:n+1]:f.write(record)
report={'status':'SINGLE_A0_TARGET_INPUT_EXTRACTED_ALL_ORIGINAL495_ROWS_NOT_MEMBERSHIP_PROOF','source_matrix_sha256':hashlib.sha256(data).hexdigest(),'single_input_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'source_functions_needed':472,'all_monomial_rows':495,'actual_original_source_columns':466,'free_Pw_columns':6,'target_key':keys[n],'source_key_match':keys[:n],'verification_command':'work/5998_exact_integer_rows work/6041_single_A0_472source_all495rows.bin work/5899_conditional_reconstruction/group0/coefficients.txt work/FUTURE_A0_ALL495_INTEGER_CHECK 4','additional_obligation':'ALL472RF proposal functions plus last6 exact comparison with-A0_j/D0. Nativeall495PASS implies PA0source membership; needfreshoriginalsource/descent/Punit/parent767 andformal770 forclassification statement.','seconds':time.monotonic()-st};Path('work/6041_single_A0_witness_input_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
