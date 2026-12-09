from pathlib import Path
s=Path('work/3775_hcube4_H3.py').read_text();needle="rank=DM(src,(48,64),K).rank();print('HCUBE4_EXACT_A3',64-rank,flush=True)"
extra="""
 from exact_multivariate_hilbert import hilbert
 rels=[[(i,j,RR[4*i+j][k])for i in range(4)for j in range(4)if RR[4*i+j][k]]for k in range(6)]
 HD,rep=hilbert(rels,K,5);print('HCUBE4_EXACT_HILBERT',HD,flush=True);Path('work/3789_hcube4_Hilbert_through5.json').write_text(__import__('json').dumps({'dimensions':HD,'reports':rep},default=str,indent=2)+'\\n')
"""
assert needle in s;s=s.replace(needle,needle+extra);exec(compile(s,'h4_finite_growth','exec'))
