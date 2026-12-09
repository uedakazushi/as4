from pathlib import Path
import json,hashlib,datetime
SF=json.load(open('work/7789_original_PL_S21_full_unit_scan.json'))['known_factors'];parents=[]
for label in ['kfive','kminus2','kminus5']:
 slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_'+label+'_all_closed_AS_exclusion';ip='research_inputs/'+slug+'.json';cp='certificates/'+slug+'_certificate.json';cert=json.load(open(cp));assert cert['input_sha256']==hashlib.sha256(Path(ip).read_bytes()).hexdigest();assert cert['status'].startswith('PASS_ALL_CLOSED_ORIGINAL_');parents.append({'claim':label,'input':ip,'input_sha256':hashlib.sha256(Path(ip).read_bytes()).hexdigest(),'certificate':cp,'certificate_sha256':hashlib.sha256(Path(cp).read_bytes()).hexdigest(),'status':cert['status'],'frozen_parent_not_rerun':True})
D={'status':'PASS_EXPLICIT_S21_ORIGINAL_SOURCE_CONTEXT_AND_ONE_KNOWN_UNIT_MODULE_PIVOT','known_factors':SF,'coefficient_ring':'QQ[k,tau, product(S21)^-1]','factor_count':21,'previous_S15_factors':SF[:15],'additional_6_AS_units':SF[15:],'new_AS_unit_frozen_parents':parents,'original_AS_scope':'Conditional on the separately frozen original S15 AS coefficient domain, plus claims789/790/791, only in the same first-I double-root globalN/selectedPunit/rank6 chart. OtherPzerocharts/fullAS4 OPEN.','original_source_root_raw_sha256':'c9c9873e392edc0e4b7f754383d4db4bf966fa13582ad702514aefb2e660db53','new_serialization':'AS4V version21; q*N*product(S21_i^e_i), each e has21 signed int64 entries. Original AS4K importer verifies every actual cell by independent integer denominator clearing. R15 inputs rejected until explicit embedding.','normalization':'Only nonzero QQconstants and the21 declared factors removed. Primitive unknown numerator retained; all21 factors independently verified pairwise nonassociate and irreducible overQQ.','full_original_unit_scan':{k:json.load(open('work/7789_original_PL_S21_full_unit_scan.json'))[k]for k in ['source_cells','classified_source_cells','all_source_cells_classified','unit_cells','distinct_source_keys_with_unit_cells','seconds']},'complete_unit_scan_records_cap':10000,'one_pivot_certificate':'work/7792_original_PL_S21_first_pivot_certificate.json','positive_pivot_coefficient':'128*k^3*(k+2)','active_residual_matrix':'/tmp/as4-research/7792_original_PL_S21_first_pivot_matrix.bin.gz','active_residual_matrix_raw_sha256':'29d77e86d24c8dd891a58e04975467d8d7fdc764dc228cd769e5e031d9c66187','old_R15_and_generic208_preserved':True,'targets_zero_or_source_membership':'OPEN','new_formal_AS_claims':0,'full_classification':'OPEN','time_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()};Path('work/7793_S21_original_source_module_context_manifest.json').write_text(json.dumps(D,ensure_ascii=False,indent=2)+'\n')
section=r'''
\clearpage
\section{二十一単元の係数環へ戻った一般係数の直接消去}
\label{sec:original-S21-first-pivot}
既証の十五因子による係数環を基礎として、同じ元の選択チャートのAS候補では
今回の三定理により
\[
 \kappa-5,\quad5\kappa-1,\quad\kappa+2,\quad2\kappa+1,
 \quad\kappa+5,\quad5\kappa+1
\]
も単元となる。これらを加えた集合を$S_{21}$とする。
ここで整域とするのは可換な係数環であり、対象代数にdomainを仮定しない。
旧十五因子形式を上書きせず、二十一個の符号付き指数を持つ別形式を用いる。
未知の分子はそのまま残し、未知の行列式を可逆化しない。

元の848源・516語行・三標的の各源係数について、
全377682セルを検査した。既知21因子だけの積と非零有理定数に分解できる係数が
29675個、該当源が782本あり、正の判定は全て元の多項式への再乗算で確認した。
因子上の有限体評価は不可能な除算の省略だけに使い、正判定は厳密除算による。
未知の$\kappa+7$や$\tau-7$を単元と誤認しない小例も検査する。

新しい因子を使う具体的な第一ピボットは、源156、語2097154の
\[
 p=128\kappa^3(\kappa+2)
\]
である。これは$S_{21}$上の単元である。
元の全379205係数を既知因子形式へ移す際に整数分母を払って再照合し、
全源・標的へ同じ列消去を施す。
全379761成分で
\[
 C_j^{\rm old}=C_j^{\rm new}+\lambda_j C_{156}^{\rm old}
\]
を整数多項式として確認した。源156と全ての$\lambda_j$を文字通り保存するため、
逆変換も明示される。単元ピボット行が零になってからその行を除くので、
残余標的の源所属と元の標的の源所属は同値である。
三標的の実分子に1を加える負例は全て拒否された。

残余は847源、515語行、三標的であり、三標的の非零行数は505、505、510である。
標的はまだ零でも所属証明済みでもない。
これは一般係数に戻った厳密な一段の加群同値であり、一般係数面のAS排除や完全分類を意味しない。
正式AS主張数は791件のままで、次は同じ既知単元消去をまとめて進める。
'''
Path('work/7793_S21_first_pivot_section.tex').write_text(section)
s=Path('work/7784_fixed_kappa_minus5_original_AS_exclusion.tex').read_text().replace('\\end{document}',section+'\n\\end{document}');Path('work/7793_original_S21_unit_pivot_methods.tex').write_text(s)
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text().replace('\\end{document}',section+'\n\\end{document}');p.write_text(s);print('S21_CONTEXT_AND_FIRST_PIVOT_DOCUMENTED')
