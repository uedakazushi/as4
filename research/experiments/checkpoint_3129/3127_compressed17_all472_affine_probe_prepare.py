from pathlib import Path
p=Path('work/3114_all472_global_affine_P_linear_probe.py').read_text();a="sources=[p for ix,p in nn['sources']]+[p*g[j]for p in cubics for j in range(12)]+quartics;assert len(sources)==1627";b="""import gzip
with gzip.open('work/2960_cubic_cache.json.gz','rt')as st:old_cubic_module=json.load(st)
cubics=[fmpq_mpoly(v['polynomial'],ctx)for v in old_cubic_module['basis']]
assert len(cubics)==15
cubics.append(fmpq_mpoly(json.loads(Path('work/2962_cubic_rank_one_completion.json').read_text())['primitive_row']['polynomial'],ctx));cubics.append(fmpq_mpoly(json.loads(Path('work/2987_fresh_original_new_cubic_replay.json').read_text())['results'][0]['new_cubic']['polynomial'],ctx));assert len(cubics)==17
sources=[p for ix,p in nn['sources']]+[p*g[j]for p in cubics for j in range(12)]+quartics;assert len(sources)==1171""";assert p.count(a)==1;p=p.replace(a,b);p=p.replace('3114','3127').replace('ALL472_AFFINE','COMPRESSED17_ALL472_AFFINE').replace('ALL472_AFFINE_ANSATZ','COMPRESSED17_ALL472_AFFINE_ANSATZ');Path('work/3127_compressed17_all472_affine_probe.py').write_text(p)
