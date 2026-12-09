from pathlib import Path
import sys,json,gzip,time,functools,random
sys.path.insert(0,str(Path('code').resolve()))
from flint import nmod_poly
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
from exact_gaussian_multivariate_function import NativeQuadraticFraction
from first_I_resonant_third_degree40_open import Ring,Elt,PRIME,modular,qqpoly,matrix_factory,determinant,selected_matrix
st=time.monotonic();graph=json.load(open('work/5085_third_Punit_boundary_graphs.json'))['records'];parent=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_uniform_Koszul_literals.json.gz','rt'));raw=json.load(open('work/5041_fresh_third_source.json'));ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));norms=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_degree40_open_literals.json.gz','rt'))['selected_norms'];cases=[]
for j,(factor,row)in enumerate((item for item in graph.items()if item[0]!='quartic')):
 cases.append({'name':'quadratic_'+str(j)+'_complement','factor':factor,'r_graph':row['Punit_r_graph'],'Y_graph':None})
 if not row['critical_r_all_Y_Pzero']:cases.append({'name':'quadratic_'+str(j)+'_critical_Yplus','factor':factor,'r_graph':row['Pzero_r_graph'],'Y_graph':row['critical_Punit_Y_graph_plus']})
row=graph['quartic'];factor='u^4-120*u^3+270*u^2-120*u+1';cases += [{'name':'quartic_complement','factor':factor,'r_graph':row['Punit_r_graph'],'Y_graph':None},{'name':'quartic_critical_Yplus','factor':factor,'r_graph':row['critical_r_graph'],'Y_graph':row['critical_Punit_Y_graph_plus']}]
skip={label for label in norms if label.startswith('distinct_points_')and all(int(j)>=2 for j in label.split('_')[-2:])};assert len(skip)==6;needed={label:row for label,row in norms.items()if label not in skip};assert len(needed)==47
outpath=Path('work/5087_third_all_boundary_Punit_graph_rank_covers.json');out=json.loads(outpath.read_text())if outpath.exists()else{'status':'WIP_BOUNDARY_PUNIT_47_CORE_RANK_COVERS','prime':PRIME,'cases':{},'omitted_redundant_cycle_pair_minors':sorted(skip)}
for icase,case in enumerate(cases):
 name=case['name'];rec=out['cases'].setdefault(name,dict(case,ranks={}));f=qqpoly(case['factor']);mod=modular(f);A=Ring(mod);Ai=IteratedQuadraticAlgebra(A,-1)
 @functools.cache
 def lp(s):return Elt(A,modular(qqpoly(s)))
 rr=Ai(lp(case['r_graph']));assert rr*rr==Ai(2)
 def dl(v):return(Ai(lp(v['real']))+Ai.generator*Ai(lp(v['imag'])))/Ai(lp(v['den']))
 def dk(v):return dl(v[0])+rr*dl(v[1])
 if case['Y_graph']is None:
  E=IteratedQuadraticAlgebra(Ai,dk(parent['s_square']))
  def de(v):return NativeQuadraticFraction(E,dk(v[0]),dk(v[1]))
 else:
  E=Ai;YY=Ai(lp(case['Y_graph']));assert YY*YY==dk(parent['s_square'])
  def de(v):return dk(v[0])+YY*dk(v[1])
 F=IteratedQuadraticAlgebra(E,de(parent['f_square']))
 def df(v):return NativeQuadraticFraction(F,de(v[0]),de(v[1]))
 Q=IteratedQuadraticAlgebra(F,df(parent['aux_square']))
 def dq(v):return NativeQuadraticFraction(Q,df(v[0]),df(v[1]))
 def norm(v):
  while isinstance(v,NativeQuadraticFraction):v=v.norm()
  return v.v
 R=[[Q(df(v))for v in row]for row in raw['R']];W=[Q(df(v))for v in raw['W']];ii=Q(Ai.generator);points=[[Q.zero,Q.one,ii,Q.zero],[Q.zero,Q.one,-ii,Q.zero]]+[[dq(v)for v in row]for row in parent['four_cycle_points']];mf=matrix_factory(R,W,points,Q,ref)
 print('BEGIN_PUNIT_GRAPH',name,'quadratic_generators',4 if case['Y_graph']is None else 3,time.monotonic()-st,flush=True)
 for label,row in needed.items():
  if label in rec['ranks']:continue
  rows=mf(label);w=row['minor'];rank=len(w['rows'])if'rows'in w else 1;n=norm(determinant(selected_matrix(rows,w),Q.zero));gg,s,t=n.xgcd(mod);rankrec={'rank':rank,'original_selected_minor':w}
  if gg.degree()>0:
   rng=random.Random(727000+icase*1000+list(needed).index(label));nr,nc=len(rows),len(rows[0])
   for attempt in range(12):
    left=[[rng.randrange(-2,3)for _ in range(nr)]for _ in range(rank)];right=[[rng.randrange(-2,3)for _ in range(rank)]for _ in range(nc)];tmp=[[sum((c*rows[a][j]for a,c in enumerate(row)if c),Q.zero)for j in range(nc)]for row in left];matrix=[[sum((tmp[i][j]*right[j][k]for j in range(nc)if right[j][k]),Q.zero)for k in range(rank)]for i in range(rank)];n=norm(determinant(matrix,Q.zero));gg,s,t=n.xgcd(mod)
    if gg.degree()==0:rankrec.update(left_integer_compression=left,right_integer_compression=right,attempt=attempt);break
   else:raise AssertionError(('GRAPH_CORE_RANK_NOT_COVERED',name,label,gg.degree()))
  assert gg[0]==1 and s*n+t*mod==nmod_poly([1],PRIME);rankrec.update(norm=list(map(int,n)),bezout_norm=list(map(int,s)),bezout_modulus=list(map(int,t)));rec['ranks'][label]=rankrec;outpath.write_text(json.dumps(out,indent=2)+'\n')
  print('PASS_PUNIT_GRAPH_CORE_RANK',name,label,time.monotonic()-st,flush=True)
 rec['all47_core_ranks_pass']=len(rec['ranks'])==47;outpath.write_text(json.dumps(out,indent=2)+'\n')
assert len(cases)==8;out['status']='PASS_ALL8_PUNIT_BOUNDARY_GRAPHS_EACH47_CORE_POSITIVE_RANKS';out['seconds']=time.monotonic()-st;outpath.write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
