from pathlib import Path
p=Path('work/6769_independent_finite_completion_trace_replay.py').read_text()
p=p.replace('(5*k+1)*t+6*k-6];','(5*k+1)*t+6*k-6,k-2,2*k-1];',1)
p=p.replace('assert magic==0x41533455 and zero==0','assert (magic==0x41533455 and zero==0)or(magic==0x41533456 and zero==11);units=9 if magic==0x41533455 else 11',1)
p=p.replace("struct.unpack_from('<9q',raw,at);at+=72;","struct.unpack_from('<'+str(units)+'q',raw,at);at+=8*units;",1)
p=p.replace("at=4;combined={};dest_scalar=None","at=4;combined={};dest_scalar=None;units=(len(vals)-4)//n-2;assert units in [9,11]and len(vals)==4+n*(units+2)",1)
p=p.replace('vals[at+2:at+11]));at+=11;','vals[at+2:at+2+units]));at+=2+units;',1)
needle="r=dict(status='PASS_INDEPENDENT_FINITE_ALL_ACTUAL_COMPLETION_EVENTS"
at=p.index(needle)
rank=r'''from flint import nmod_mat
allrows=sorted({row for col in expected.values()for row in col});source_keys=rkeys[:-nt];source_rank=nmod_mat([[expected[key].get(row,0)for key in source_keys]for row in allrows],p).rank();augmented_rank=nmod_mat([[expected[key].get(row,0)for key in rkeys]for row in allrows],p).rank()
print('FINITE_RANK_DIAGNOSTIC_ONLY',source_rank,augmented_rank,'word_rows',len(allrows),flush=True)
'''
p=p[:at]+rank+p[at:]
p=p.replace("prime=p,kappa=k,tau=t,source=source,","prime=p,kappa=k,tau=t,finite_source_rank_diagnostic_only=source_rank,finite_augmented_rank_diagnostic_only=augmented_rank,finite_word_rows=len(allrows),rank_is_NOT_a_char0_upper_bound=True,source=source,",1)
Path('work/6793_eleven_unit_independent_scalar_replay.py').write_text(p)
