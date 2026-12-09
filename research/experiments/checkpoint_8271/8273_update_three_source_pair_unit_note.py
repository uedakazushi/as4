from pathlib import Path
import json,shutil
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));assert(c['candidate_pool_completed_unit_pivots'],c['candidate_pool_source_AXPY_operations'])==(8,166)
r=json.load(open('work/8268_unit205_canonical_G9_count_outcome.json'));assert r['output_RAW_bytes']==3097858897
extra=r'''

続いて、一次の商で二つの低次数分子の拡張最大公約数を使うと、
源1441、1633、1464の三分子から同じ既知単元を作る恒等式が得られた。
係数は合計92項であり、以前の五源128項からさらに小さくなった。
単元係数を持つ生成元を選ぶ方法は使わず、零補助源205へ三項を加える。
新しい全入力から実成分を再抽出して恒等式を独立に確認し、
全132成分で46853項の源を構成した。
実出力照合と実子削除後の全再生成を通過し、
156源、132行、16764276項、1347642413バイト、源加算累計166項となった。
既知単元成分は二つあるが、単元消去はまだ八段である。

新しく構成した単元を使う消去の全列見積りは、
131行、26622993項、3097858897バイトで完了した。
三標的の合計は926033項であり、旧候補より小さい。
この状態を保存してから、既存の圧縮上限のまま実検証へ進む。
一方、256MiBの標準出力断片での圧縮比較では、圧縮窓の拡大は改善せず、
レベル11の改善は約1.4\%にとどまった。レベル15は所定の時間上限で停止した。
断片を完全な行列や所属の証明とみなすことはなく、圧縮設定は変更していない。
'''
shutil.copy2('as4_plan_ja_20261024_v1.pdf','work/8273_before_main.pdf')
shutil.copy2('work/8256_original_S21_source_preconditioner_and_compressed_proof.pdf','work/8273_before_aux.pdf')
for source,dest in [('as4_plan_ja_20261024_v1.tex','as4_plan_ja_20261024_v1.tex'),('work/8256_original_S21_source_preconditioner_and_compressed_proof.tex','work/8273_original_S21_three_source_pair_unit.tex')]:
 s=Path(source).read_text();assert '源1441、1633、1464の三分子'not in s
 Path(dest).write_text(s.replace('\\end{document}',extra+'\n\\end{document}'))
print('THREE_SOURCE_PAIR_UNIT_NOTE_APPENDED')
