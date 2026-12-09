from pathlib import Path
import json,shutil
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));assert(c['candidate_pool_completed_unit_pivots'],c['candidate_pool_source_AXPY_operations'])==(7,25)
assert c['active_raw_sha256']=='c56f7808bb6782aeb7af0f28a8eae76bf4cda50dd0e77ca4741fbfaa0ed8144f'
for name in ['8168_trace27_multiplier_extraction_certificate','8172_actual_zero_auxiliary_independent_certificate','8174_multi_GF_diagnostic_certificate','8177_count_forecast_certificate']:assert json.load(open('work/'+name+'.json'))['status'].startswith('PASS_')
diag=json.load(open('work/8175_original_common_denominator_rank_diagnostic.json'));assert len(diag['points'])==10 and diag['modular_rank_obstructions']==0
extra=r'''
\clearpage
\section{七段目までの消去と零補助源による四源の合成}
途中で159源へ選び直した作業用部分加群について、
多項式係数の次数を三まで調べると七源の単元合成が得られた。
源407を置き換えて得た列は13696項、133座標であり、
この列を用いる第六段は全19252個の実出力成分と18753個の変更成分の整数恒等式、
実子の削除後の全1078733760バイトの再構成を通過した。

続く候補では、係数の次数三で十源、次数四で九源の二つの合成を比較した。
実出力を保存しない全列の再符号化による見積りでは、
前者が18877243項、1798629234バイト、
後者が19179871項、1707713015バイトだった。
後者は項数が302628多いが、バイト数が90916219少なく、
現在の実出力サイズ制限に余裕があるため、後者を選んだ。
この見積りを所属証明とせず、その後に実出力を作り、
全成分の独立照合と実子の削除後の再構成を行った。
全出力のハッシュ、バイト数、項数と操作記録は事前の全列見積りと一致した。
これで作業用の単元消去は七段、157源、133行となった。

\begin{center}
\small
\begin{tabular}{lrrrr}
\toprule
作業段階 & 源数 & 支持行数 & 分子項数 & 非圧縮バイト数\\
\midrule
途中選択後 &159&135&13720561&900692753\\
六段後 &158&134&15261570&1078733760\\
七段後 &157&133&19179871&1707713015\\
零補助源への合成後 &157&133&19315656&1719112135\\
\bottomrule
\end{tabular}
\end{center}

七段目の後の実データからは、既知単元の成分は見つからなかったが、
四源の分子の多項式結合として
$U=(k^2-k\tau+2k+1)^2$ が得られた。
四つの係数は、二十一の既知因子を除いた残りがいずれも非定数であり、
この局所化環の単元ではないことも独立に確認した。
そこで、現在の全座標で零であることを全入力照合付きで確認した源182を使った。
実際の座標を $b_j=u_jN_j$ とし、$\sum_j a_jN_j=U$ に対して
源182へ $\sum_j(a_j/u_j)C_j$ を加える。
分母は既知の単元だけであり、係数 $a_j$ や未知の分子 $N_j$ は逆転しない。
この構成列は135785項、133座標となった。
実源の初等操作の全出力照合と、削除後の全1719112135バイトの再構成を通過し、
三標的の全列は変更されなかった。既知単元の成分を一つ得たが、
これは源への加算であって、単元消去の段数を八段へ進めたわけではない。
源への加算は作業用部分加群で累計25項となった。

次の一段の全列見積りでは17792428項、1409596986バイト、132行となる。
この見積りでは行列を保存する出力は零バイトであり、
次の段の実出力とその独立検証はまだ行っていない。
全677源の検証済み親は十一段のまま保持し、部分加群の段数と区別する。
元の全309座標での三標的零、一般の必要性、完全分類はいずれも未達である。

\clearpage
\section{二つの分母が消える有限体点での元行列の診断}
反射で結ばれた二つの残余分母 $D(k,\tau)$ と $k^{39}D(k^{-1},\tau)$ だけでは
局所化環を被覆できないことは既に確認した。
これを元の標的の非所属と取り違えないため、両分母が同時に零となり、
二十一因子が全て非零となる有限体点で、元の行列を直接調べた。
十二の小さい素数を使って点を探し、
素数103、127、131で各二点、151で四点の計十点を得た。
両分母の消滅は二つの別の評価方法で一致し、全既知因子の非消滅も確認した。

元の848源、三標的、516行の整数係数行列を全て読み込んだ。
全379205成分、11200934項と全入力のハッシュを確認し、
各点で源の階数、各標的を加えた階数、三標的を全て加えた階数を計算した。
十点全てで、これらの階数は311であった。
検証器は別の小例で、独立の整数による行消去と全ての階数が一致し、
源の像に入らない標的を加えると階数が上がる例も正しく検出した。
重複した座標、不正な入力ハッシュ、既知因子が零となる点、
合成数を法とする指定、重複した点は拒否した。

この結果は、調べた有限体点で階数による障害が現れなかったという診断である。
標数零での階数上界、元の標的の所属、あるいは全係数値の網羅性の証明ではない。
引き続き、元の全座標に対する $R$ 線形回路と整数恒等式による正の証明を必要とする。
'''
shutil.copy2('as4_plan_ja_20261024_v1.pdf','work/8180_before_main.pdf');shutil.copy2('work/8154_original_S21_pool_five_units_and_nonunit_rows.pdf','work/8180_before_aux.pdf')
for source,dest in [('as4_plan_ja_20261024_v1.tex','as4_plan_ja_20261024_v1.tex'),('work/8154_original_S21_pool_five_units_and_nonunit_rows.tex','work/8180_original_S21_pool_seven_units_zero_aux_and_rank_diagnostic.tex')]:
 s=Path(source).read_text();assert '七段目までの消去と零補助源による四源の合成'not in s;Path(dest).write_text(s.replace('\\end{document}',extra+'\n\\end{document}'))
print('SEVEN_POOL_UNITS_ZERO_AUX_AND_MODULAR_DIAGNOSTIC_NOTE_WRITTEN')
