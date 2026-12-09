from pathlib import Path
text=Path('work/explore596_full_pfaffian_generators.py').read_text();text=text.replace("indices=[4,5,8,10,11,14,0,1,2,9,12,13,15,16]","indices=list(range(18))");text=text.replace('for j in[3,6,7,17]:z[j]=s.Integer(1)','')
text=text[:text.index('p=pf(tuple(range(6)))')]+'''p=pf(tuple(range(6)));nonzero=[j for j,w in enumerate(D['weights'])if w!=[1,1,1,1]]
body='LIB "/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD/customstd.so";\\nring r=0,('+','.join(map(str,symbols))+'),dp;\\nideal J='+','.join(map(fmt,polys))+';\\nideal nz='+','.join('z'+str(j)for j in nonzero)+';\\nideal G=satstdInternal(J,nz);\\npoly p='+fmt(p)+';\\nprint("SIZE");size(G);print("PF_REMAINDERS");reduce(p,G);reduce(p^2,G);reduce(p^3,G);\\nwrite("work/605_homogeneous_torus_basis.txt",string(G));\\nprint("COMPLETED");quit;\\n';Path('work/605_homogeneous_torus.sing').write_text(body);print('GENERATED',len(polys),len(body),time.monotonic()-start,flush=True)
'''
exec(text)
exec(Path('work/run596_full_pfaffians.py').read_text().replace('596_full_pfaffians.sing','605_homogeneous_torus.sing').replace('596_full_pfaffian_solve.log','605_homogeneous_torus.log').replace('596_solve_report.json','605_solve_report.json').replace("'field_characteristic':1009","'field_characteristic':0"))
