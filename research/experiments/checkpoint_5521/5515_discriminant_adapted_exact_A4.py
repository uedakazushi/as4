from pathlib import Path
exec(Path('work/5512_K_deformation_discriminant_normalized_exact_A4.py').read_text().split('G=GG')[0])
G=GG
kg=GaussianFraction(G,pol(k.a.real),pol(k.a.imag),pol(k.a.den));ug=GaussianFraction(G,pol(uu.a.real),pol(uu.a.imag),pol(uu.a.den))
M=[[G.one,G.zero,G.zero,G.zero],[G.zero,ug,ug,G.zero],[G.zero,-G(2)/kg,-kg,G.zero],[G.zero,G.zero,G.zero,G.one]]
RR=[[sum((M[i][a]*RR[4*i+j][c]*M[j][b]for i in range(4)for j in range(4)),G.zero)for c in range(6)]for a in range(4)for b in range(4)]
assert all(not RR[w][j]for w in [5,10]for j in range(6))
print('FIXED_POINTS_ADAPTED_EXACT',time.monotonic()-st,flush=True)
exec(Path('work/5512_K_deformation_discriminant_normalized_exact_A4.py').read_text().split('G=GG')[1].join(['G=GG','']).replace('work/5512_','work/5515_'))
