from pathlib import Path
exec(Path('work/5595_triple_cubic_PL_modular_probe.py').read_text().split('mons=sorted')[0])
for name,coefficient,at in [('GF3','1009',3),('QQt','(0,t)',None)]:
 def expr(q):return str(q if at is None else q.compose(*v,ctx.constant(at)))
 out=['ring r='+coefficient+',('+','.join('v'+str(j)for j in range(12))+',zz),dp;','option(redSB);','poly P='+expr(P)+';','ideal I='+','.join(expr(q)for q in Q+[pf(tuple(range(6))+tail)for tail in itertools.combinations(range(6,12),2)])+',zz*P-1;','print("START_TRIPLE_FULL_ORIGINAL_SATURATION");','ideal G=std(I);','print("SAT_G_SIZE");print(size(G));','print("SAT_G_DIM");print(dim(G));','print(G);','quit;']
 Path('work/5596_triple_'+name+'.sing').write_text('\n'.join(out)+'\n')
print('EXPORTED_FULL_ORIGINAL_15Q_15BORDER_PHI_PUNIT')
