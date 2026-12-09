from pathlib import Path
import shutil,json
assert json.load(open('work/8230_low_degree_quotient_independent_scalar_certificate.json'))['status'].startswith('PASS_')
r=json.load(open('work/8232_low_degree_quotient_count_outcome.json'));assert r['output_RAW_bytes']==3681114509
extra=r'''

その後、同じ一次行について、補助源193を除く全生成元から134成分を再抽出した。
商での一変数多項式の定数係数関係を用いると、
源404、1409、1382、1441の四つと源1464の五分子で同じ単元を合成できた。
係数の合計は128項で、実分子との恒等式を再び独立に確認した。
全132成分で構成した源は58310項となり、以前の137544項より小さくなった。

この候補の消去後の全列を保存せずに標準形で数えると、
131行、30065858項、3681114509バイトとなった。
三標的の項数の合計は1020668である。
これは元の全源・全標的を読んだ出力量の見積りであり、実出力の検証ではない。
現在の展開保存上限を超えるため、この消去もまだ実適用しない。
次は保護した生成元を使って先に一つの行を相殺し、
後続の消去まで含めた全列の大きさで操作を比較する。
'''
shutil.copy2('as4_plan_ja_20261024_v1.pdf','work/8240_before_main.pdf')
shutil.copy2('work/8223_original_S21_lifted_quotient_unit_identities.pdf','work/8240_before_aux.pdf')
for source,dest in [('as4_plan_ja_20261024_v1.tex','as4_plan_ja_20261024_v1.tex'),('work/8223_original_S21_lifted_quotient_unit_identities.tex','work/8240_original_S21_low_degree_quotient_relations.tex')]:
 s=Path(source).read_text();assert '源404、1409、1382、1441'not in s
 Path(dest).write_text(s.replace('\\end{document}',extra+'\n\\end{document}'))
print('LOW_DEGREE_QUOTIENT_RELATION_NOTE_APPENDED')
