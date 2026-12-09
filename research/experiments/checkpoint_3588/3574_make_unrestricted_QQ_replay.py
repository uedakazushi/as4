from pathlib import Path
s=Path('work/3565_general_QQ_quadric_witness_replay.py').read_text()
s=s.replace("Q=json.loads(gzip.decompress(Path('work/3491_global_QQ_low_quadrics_d2.json.gz').read_bytes()));ids=list(map(int,Path(prefix+'_target_groups.txt').read_text().split()));","meta=[tuple(map(int,line.split()))for line in Path(prefix+'_target_groups.txt').read_text().splitlines()];")
s=s.replace("pm=[pars[0]**a*pars[1]**b*pars[2]**c for a,b,c in Q['parameter_monomials']];","qmons=list(itertools.combinations_with_replacement(range(12),2));")
a=s.index('@functools.cache\ndef quad(');b=s.index('def mon(m):',a);s=s[:a]+s[b:]
a=s.index(' assert len(H)==len(ids)*ts;');b=s.index('\n if not q:',a);s=s[:a]+''' assert len(H)==len(meta);q=sum((c*mon(m)*v[qmons[ix][0]]*v[qmons[ix][1]]for c,(ix,m)in zip(H,meta)if c),zero)'''+s[b:]
a=s.index("R=json.load(open('work/3555");b=s.index(';allq=known+',a)
s=s[:a]+'''K=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_four_necessary_quadrics.json'));J=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json'));known=[fmpq_mpoly(K['records'][i]['quadric'],ctx)for i in K['independent_record_indices']]+[fmpq_mpoly(q,ctx)for q in J['new_quadrics']]'''+s[b:]
Path('work/3574_unrestricted_QQ_witness_replay.py').write_text(s)
