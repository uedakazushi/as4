from pathlib import Path
import sys,json,time,importlib.util
sys.path.insert(0,'code')
st=time.monotonic();spec=importlib.util.spec_from_file_location('simple_candidate','work/5705_simple_marked_rational_candidate_family.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);F,zero,one,C,pf,frame=m.F,m.zero,m.one,m.C,m.pf,m.frame;P=m.P;inv=[[zero]*6 for _ in range(6)]
for i in range(6):
    for j in range(i+1,6):
        inv[i][j]=((-1)**(i+j))*pf(tuple(k for k in range(6)if k not in [i,j]))/P;inv[j][i]=-inv[i][j]
assert all(sum((C[i][k]*inv[k][j]for k in range(6)),zero)==int(i==j)for i in range(6)for j in range(6));B=[[sum((C[i+6][k]*inv[k][j]for k in range(6)),zero)for j in range(6)]for i in range(6)];print('GENERIC_GRAPH_MATRIX_READY','nonzero',sum(bool(v)for row in B for v in row),'terms',sum(len(v.real)+len(v.imag)for row in B for v in row),'seconds',time.monotonic()-st,flush=True)
rels=[[frame[w][j]+sum((frame[w][k+6]*B[k][j]for k in range(6)),zero)for w in range(16)]for j in range(6)];enc=lambda v:{'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
report={'status':'PASS_EXACT_GENERIC_RELATION_GRAPH_NORMALIZATION_GROWTH_PENDING','graph_matrix':[[enc(v)for v in row]for row in B],'relations':[[enc(v)for v in row]for row in rels],'relation_term_counts':[sum(len(v.real)+len(v.imag)for v in row)for row in rels],'seconds':time.monotonic()-st};Path('work/5706_simple_candidate_graph_relations.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['relation_term_counts'],report['seconds'],flush=True)
