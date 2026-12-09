from pathlib import Path
p=Path('work/3012_eta1_49_cubic_candidate_open.py').read_text();p=p.replace('range(11)','range(12)').replace('m[:11]','m[:12]').replace('(0,)*11','(0,)*12')
p=p.replace("form=ng[j]-param(s.diff(expr,t))*ng[9]-param(expr.subs(t,0));", "form=ng[j]-param(s.diff(expr,t))*ng[9]-param(expr.subs(t,0))*ng[11];")
p=p.replace("ng[9]**2+ng[-1]*ng[9]+1", "ng[9]**2+ng[-1]*ng[9]*ng[11]+ng[11]**2")
p=p.replace("'ring R=0,(hh,ee,'+','.join(names)+'),dp;short=0;ideal J='", "'ring R=(0,xi),('+','.join(names[:-1])+'),dp;short=0;ideal J='")
p=p.replace("+',hh*('+ser(P)+')-1,ee*xi*(xi-2)*(xi+2)*(2*xi+5)-1;", "+',('+ser(P)+')-1;")
p=p.replace('3012','3016').replace('ETA1_49','ETA1_P_ONE49').replace('EXACT_ETA1_49','EXACT_GENERIC_ETA1_P_ONE49').replace('TIMEOUT_NO_ETA1_COVERAGE_RESULT','TIMEOUT_NO_GENERIC_ETA1_P_ONE_COVERAGE_RESULT')
Path('work/3016_eta1_P_one_generic.py').write_text(p);compile(p,'P_one_generic','exec')
