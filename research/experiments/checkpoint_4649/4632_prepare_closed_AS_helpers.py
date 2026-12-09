from pathlib import Path
s=Path('work/4626_candidate_field_growth.py').read_text();start=s.index('CTX=');end=s.index('\ndef relations(');part=s[start:end];part=part.replace("CTX=fmpq_mpoly_ctx.get", "CTX=fmpq_mpoly_ctx.get")
w=Path('work/4629_candidate_finite_filtration.py').read_text();wrap=w[w.index('class Elt:'):w.index('\ndef echelon(')]
Path('code/exact_gaussian_number_field.py').write_text('"""Exact QQ(i)[T]/h arithmetic and certified change of primitive element.\n\nThe caller proves h irreducible over QQ(i). QQ regular representations\nverify inverses; primitive changes include a full invertible QQ Krylov basis.\n"""\nimport functools\nfrom flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly\n'+part+'\n'+wrap+'\n')
a=s[s.index('def relations('):s.index('\ndef exact_quotient')];a=a.replace('def relations(rec,K,W,source,family):','def original_algebra(rec,K,W,source,family):');a=a[:a.index(' return [[(i,j,RR')]+''' FC=[[sum((K.mul(LL[i][j],C[j][k]) for j in range(12)),Z) for k in range(12)] for i in range(16)]
 tensor=[sum((K.mul(FC[i][k],LL[j][k]) for k in range(12)),Z) for i in range(16) for j in range(16)]
 assert all(tensor[64*b+16*c+4*d+a]==K.mul(ii,tensor[64*a+16*b+4*c+d]) for a,b,c,d in itertools.product(range(4),repeat=4))
 return C,LL,RR,tensor
'''
Path('code/diagonal_closed_candidate_algebra.py').write_text('"""Original Gaussian relation frame, cyclic C and quartic tensor at a closed candidate."""\nimport functools,itertools\nfrom flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly\nfrom exact_gaussian_number_field import CTX,tt,ii,Z,O\n'+a)
print('EXACT_NUMBER_FIELD_AND_ORIGINAL_ALGEBRA_HELPERS_WRITTEN')
