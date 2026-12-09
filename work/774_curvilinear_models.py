exec(open('work/677_probe_finite_projection_rank.py').read().split("print('PFAFFIAN'")[0])
print('MODEL',chosen,'PF_TERMS',len(p),'GENERATORS',len(gens),'TERMS',sum(len(q)for q in gens.values()),flush=True)
for char in(0,1009):
 prefix=f'work/774_{chosen}_{char}';Path(prefix+'.sing').write_text('ring r='+str(char)+',('+','.join(map(str,v))+',h),dp;\nideal J='+','.join(str(q).replace('**','^')for q in gens.values())+',h*('+str(p).replace('**','^')+')-1;\nideal G=slimgb(J);print("SIZE");size(G);print("DIM");dim(G);write("'+prefix+'_basis.txt",string(G));print("COMPLETED");quit;\n')
