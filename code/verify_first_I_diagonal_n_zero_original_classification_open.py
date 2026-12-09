"""Fresh actual source-minor atlas on n0 and exact old-chart weight obstruction.

600s/2GiB;actual original1365x1665,conditional495x1170,boundary330x1035.
Finite NONZERO indexed determinants certify a proper charzero open.The old
minor vanishing is proved over QQ[s] by homogeneous weight count,not finite
zeros.AS and fulliso use the exact allclosed cubic-symmetry theorem120.
"""
import argparse,collections,hashlib,itertools,json,resource,signal,time
from flint import nmod_mat
from first_I_diagonal_n_zero_polynomial_source import construct
from first_I_diagonal_original_finite_source import source
from first_I_diagonal_original_boundary_ranks import conditional_source
from first_I_diagonal_L0_exact_original_linears import pivots
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_n_zero_original_classification_open.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,Q,Pf,P,_=construct();ww=[0,2,1,0,1,1,2,2,0];u=B.gens()[:9];raw=[q*u[i]*u[j]for q in Q for i in range(9)for j in range(i,9)]+Pf;sourceweights=[]
    for q in raw:
        ws={int(sum(a*b for a,b in zip(m,ww))%3)for m,c in q.to_dict().items()};assert len(ws)==1;sourceweights.append(next(iter(ws)))
    old=archive('certificates/first_I_diagonal_indexed_closed_coverage_open.json.gz');mons=[tuple(w.count(j)for j in range(9))for w in itertools.combinations_with_replacement(range(9),4)];oldrr=old['delta471_definition']['monomial_row_indices'];oldcc=old['delta471_definition']['source_column_indices'];rc=collections.Counter(sum(a*b for a,b in zip(mons[j],ww))%3 for j in oldrr);cc=collections.Counter(sourceweights[j]for j in oldcc);rankupper=sum(min(rc[j],cc[j])for j in range(3));assert[rc[j]for j in range(3)]==[158,158,155]and[cc[j]for j in range(3)]==[159,156,156]and rankupper==469
    p=1009;n=0;t=3
    def minor(M,expected):
        cols=pivots(M);assert len(cols)==expected;rows=pivots(nmod_mat([[M[i,j]for i in range(M.nrows())]for j in cols],p));assert len(rows)==expected;det=int(nmod_mat([[M[i,j]for j in cols]for i in rows],p).det());assert det;return {'monomial_row_indices':rows,'source_column_indices':cols,'determinant_mod1009':det,'shape':[M.nrows(),M.ncols()],'rank':expected}
    columns,targets,omons,packed=source(p,n,t);OR=minor(nmod_mat([[int(q.get(m,0))for q in columns]for m in omons],p),1132);OR['packed_degree4_monomial_rows']=[sum(a<<(4*j)for j,a in enumerate(omons[i]))for i in OR['monomial_row_indices']];FB,FQ,data,cmons,FP=conditional_source(p,n,t);CR=minor(nmod_mat([[int(q.get(m,0))for q in data]for m in cmons],p),471);assert cmons==mons
    mons2=[tuple(w.count(j)for j in range(9))for w in itertools.combinations_with_replacement(range(9),2)];where={m:i for i,m in enumerate(mons2)};cols=[a*45+where[m]for a in range(15)for m in mons2 if not m[8]]+list(range(675,1170));bmons=[m for m in cmons if not m[8]];BR=minor(nmod_mat([[int(data[j].get(m,0))for j in cols]for m in bmons],p),330);BR['full1170_source_column_indices']=[cols[j]for j in BR['source_column_indices']]
    rowsweight=[sum(a*b for a,b in zip(cmons[i],ww))%3 for i in CR['monomial_row_indices']];colsweight=[sourceweights[j]for j in CR['source_column_indices']];assert[rowsweight.count(j)for j in range(3)]==[157]*3 and[colsweight.count(j)for j in range(3)]==[157]*3
    T=9;L=1-T;M=1-T;G=-T*T+8*T-25;H=T*T-8*T+25;D=(T-4)*L*M*G*H;assert D;paths=['code/first_I_diagonal_n_zero_polynomial_source.py','code/first_I_diagonal_original_finite_source.py','code/first_I_diagonal_original_boundary_ranks.py','code/first_I_diagonal_L0_exact_original_linears.py','certificates/first_I_diagonal_indexed_closed_coverage_open.json.gz','certificates/first_I_diagonal_generic_original_exhaustion.json.gz','certificates/first_I_diagonal_h1_all_individual_Punit_closed_AS.json.gz','certificates/first_I_diagonal_n_zero_constructed_all_individual_Punit_AS.json.gz']
    out={'status':'NONEMPTY_ALLCLOSED_ORIGINAL_nZERO_AS_CLASSIFICATION_OPEN_OUTSIDE_OLD_FIXED_ATLAS','base':'n=0,t(t^2-4)!=0,charzero','exact_old_indexed471_vanishing':{'coefficient_ring':'QQ[s]','variable_weights_mod3':ww,'all1170_original_source_polynomials_weight_homogeneous_exactly':True,'all_source_weights':sourceweights,'old471_row_weight_counts':[rc[j]for j in range(3)],'old471_column_weight_counts':[cc[j]for j in range(3)],'exact_rank_upper_bound':rankupper,'conclusion':'Oldselected471determinant vanishes IDENTICALLY on whole n0 axis;not inferred from finite zeros.'},'new_indexed_original1132_minor':OR,'new_indexed_conditional471_minor':CR,'new_indexed_boundary330_minor':BR,'new_conditional_square_block_sizes':[157,157,157],'nonempty_exact_rational_seed':{'n':0,'t':3,'p':1009,'actual_minor_residues':[OR['determinant_mod1009'],CR['determinant_mod1009'],BR['determinant_mod1009']],'D109_integer_value':D,'all12_distinct':True,'allKoszulAS4':True,'ordinary_graded_classes_per_Nakayama_sign':2,'allAut':'Gm'},'open_definition':'V0=D(t(T-4)delta0_1132(t)delta0_471(t)beta0_330(t)) inside n0;actual source determinants with saved row/column indices,not expanded polynomials.The same index selections define an open in the original n,t plane containing n0,t3.','original_exhaustion_argument':'Global original augmented1133 and conditional472minor polynomial-zero bounds extend to the new index open.Nonzero1132 gives3Lnecessity;rank471 plusgamma-boundary330 makes the conditional affine coefficient algebra finiteflat24 by the existing freeR4 to affine-algebra argument.GenericPzero12kernel and flatK12 quotient imply A[P^-1]=K12[P^-1] by theorem118,with arbitrarybasechange.No simultaneousPunit or extra remaining-root norm condition is needed.','AS_and_full_iso_Aut_on_open':'Every originalmainPunitcandidate is exactly a constructedindividualPunitgeometricpoint;allAS and fullfixed-tS3orbits/Aut by theorem120.Counts6and1class/sign on (T-1)(T2-8T+25)(4T-7)=0,otherwise12and2classes/sign;allAutGm andidentityonlyunipotent.Fullbetween-parameter finite12matrixcriterion is retained.','pinned_inputs':{z:hashlib.sha256((ROOT/z).read_bytes()).hexdigest()for z in paths},'limits':['Determinants are explicitly indexed and nonzero,not claimed expanded/factored or to cover the whole axis.','The oldsourceatlas misses the entire axis by the exact469weightbound;the new one is nonempty but its complement remains open.','n0t1 is separately completed by theorem121,even though every471minor vanishes there.','Pzero recognition,L0wholecurve,other sourcecomplements/forms/globalAS4remainOPEN.']};assert time.monotonic()-start<600;signal.alarm(0);print('PASS exact old n0 minor obstruction and new original AS classification open','seedminors',out['nonempty_exact_rational_seed']['actual_minor_residues'],'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(out))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');a=p.parse_args();out=compute()
    if a.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'n0 originalclassification open replay mismatch'
