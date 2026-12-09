from pathlib import Path
import json,subprocess,runpy,gzip,struct,hashlib,time
from flint import nmod_poly,nmod_mat
start=time.monotonic();K=-5;P=1000000007;sha='2f35ec7693eaf0aec3140cb225f28b990cd1a89ac30ca7838a0684990205f85c';root='/tmp/as4-research/7776_kminus5_original_nine_B_root_AS4K.bin';words='work/7776_kminus5_B_words.txt';base='/tmp/as4-research/7778_kminus5_original_B';stages=[]
def run(args,name):
 t=time.monotonic()
 with open('work/7778_'+name+'.txt','w')as f:subprocess.run(args,stdout=f,stderr=subprocess.STDOUT,check=True)
 stages.append({'stage':name,'seconds':time.monotonic()-t});print('KMINUS5_STAGE',name,stages[-1]['seconds'],flush=True)
run(['work/7759_export_original_GF_signed_kappa',root,str(P),words,base+'_GF',sha,str(K)],'GF_export');run(['work/7759_export_original_QQ_signed_kappa',root,words,base+'_QQ',sha,str(K)],'QQ_export');Q=json.load(open(base+'_QQ_report.json'));G=json.load(open(base+'_GF_report.json'));assert Q['specialization_kappa']==G['specialization_kappa']==K
run(['work/7759_reduce_QQ_to_GF',base+'_QQ_matrix.bin.gz',str(P),base+'_reduced',Q['output_raw_sha256']],'QQ_to_GF');R=json.load(open(base+'_reduced_report.json'));assert R['output_raw_sha256']==G['output_raw_sha256'];Path('work/7778_kminus5_original_B_QQ_direct_GF_binding.json').write_text(json.dumps({'status':'PASS_ORIGINAL_PL_KMINUS5_EXACT_QQ_AND_DIRECT_GF_ENTIRE_RAW_BYTE_EQUALITY','QQ_export':Q,'GF_export':G,'GF_reduction':R},indent=2)+'\n')
read=runpy.run_path('work/7664_fixed_GF_matrix_codec.py')['decode_fixed_GF_matrix'];A=read(base+'_GF_matrix.bin.gz');values=[[int(nmod_poly(F,P)(7))for F in c['polynomial_coefficients']]for c in A['columns']];RR,rank=nmod_mat(values[:A['sources']],P).rref();assert nmod_mat(values,P).rank()==rank;indices=[next(j for j in range(A['rows'])if RR[i,j])for i in range(rank)];retained=[A['word_rows'][i]for i in indices];raw=bytearray(struct.pack('<IIQqIII',0x41533455,2,P,K,rank,A['sources'],A['targets']))
for w in retained:raw+=struct.pack('<Q',w)
for f in A['known_linear_factors']:raw+=struct.pack('<QQ',*f)
for c in A['columns']:
 raw+=struct.pack('<I6q',c['key'],*c['known_unit_scale_exponents'])
 for i in indices:
  F=c['polynomial_coefficients'][i];raw+=struct.pack('<I',len(F))
  for v in F:raw+=struct.pack('<Q',v)
slice=base+'_candidate_slice_matrix.bin.gz';Path(slice).write_bytes(gzip.compress(raw,mtime=0));slicesha=hashlib.sha256(raw).hexdigest();Path('work/7778_kminus5_candidate_words.txt').write_text(str(rank)+'\n'+'\n'.join(map(str,retained))+'\n');Path('work/7778_kminus5_candidate_slice_binding.json').write_text(json.dumps({'status':'CANDIDATE_COORDINATE_SLICE_NO_ROW_EQUIVALENCE_ASSUMED','kappa':K,'tau':7,'source_augmented_rank':rank,'full_GF_raw_sha256':A['raw_sha256'],'slice_GF_raw_sha256':slicesha,'retained_word_rows':retained,'retained_row_indices':indices},indent=2)+'\n');print('KMINUS5_CANDIDATE_ROWS',rank,flush=True)
run(['work/7759_GF_source_image',slice,base+'_module',slicesha],'GF_source_module');M=json.load(open(base+'_module_report.json'));assert all(M['target_membership_over_localized_finite_field']);Path('work/7778_kminus5_source_module_report.json').write_text(json.dumps(M,indent=2)+'\n');run(['work/7759_extract_GF_witness',base+'_module_trace.bin.gz',base+'_extracted',M['trace_raw_sha256'],slicesha],'GF_extract_witness')
wr=bytearray(gzip.open(base+'_extracted_witness.bin.gz','rb').read());assert struct.unpack_from('<I',wr,24)[0]==rank and struct.unpack_from('<I',wr,36)[0]==64;wr[24:28]=struct.pack('<I',A['rows']);wr[40:104]=A['raw_sha256'].encode();W=base+'_full495_GF_witness.bin.gz';Path(W).write_bytes(gzip.compress(wr,mtime=0));verify=runpy.run_path('work/7673_check_fixed_GF_source_witnesses.py')['verify'];V=verify(base+'_GF_matrix.bin.gz',W);assert V['identities']==1485;V.update(candidate_row_equivalence_not_assumed=True,all_original_full495_word_coordinates_checked=True);Path('work/7778_kminus5_full495_GF_witness_identity_certificate.json').write_text(json.dumps(V,indent=2)+'\n');Path('work/7778_kminus5_original_B_stages.json').write_text(json.dumps(stages,indent=2)+'\n');print('KMINUS5_ORIGINAL_B_FULL_GF_POSITIVE',V['details'],time.monotonic()-start,flush=True)
