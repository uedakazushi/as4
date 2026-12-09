# AS4 の全モジュライ成分と次元を決定する

2026-12-03 / 研究第508版・モジュライ稿第31版・運用版29。研究方針と STATE.moduli を正本とする実行指示。

## 最優先目標と終了条件

標数零の代数閉体上、連結・局所有限・次数一生成、大域次元4、Hilbert級数
(1-t)^(-4) の AS 正則代数を、次数付き同型について扱う。
関係点集合 U の閉包の全既約成分、各成分の一般表示・関係空間次元・一般自己同型群次元・
一般同型商次元・商スタック次元を決める。有限被覆からの網羅性、像閉包の重複除去と
包含極大性が証明されて初めて全決定とする。成分候補や認定成分の追加だけで完了にしない。

ユーザーは本目標を最優先に指定した。証明の簡素化・公表編集・形式化は、この目標に
直接必要な部分を先に行い、独立した副課題を優先して再開しない。
具体的な数学的誤り・前提不足が判明した場合はその訂正を優先する。

## 再開と具体的作業

1. 最新 main、research/plan_ja.tex、AGENTS.md、research/HANDOFF.md を読む。
   現行課題は python3 scripts/research_context.py で表示する。
2. research/MODULI.md と papers/as4-moduli.tex から、既認定成分と今回必要な命題を読む。
   38参照は成分数でなく、係数表示を取り出す索引である。
3. research/moduli/terminal_atlas.json の各入力について、係数域、許容条件、
   六関係、相対自己同型、通常右twistの写像を実際に抽出する。
   未抽出の枝と未確認の正則性を明示し、一般点だけの表を全閉点の被覆に使わない。
4. 相対自己同型の既約成分と、安定化群が増える特殊層を分ける。
   既認定成分への包含・像の一致を具体的な座標変換または支配写像で証明し、
   残る像には消去・一般ファイバー・局所接空間を使う。
5. 滑らかな AS 族の微分階数と次数三決定式スキームの接空間次元を比較する。
   低次数階数だけで AS 性・網羅性を結論しない。既知族名、HH次元、
   パラメータ数をそのまま成分数・像次元へ読み替えない。
6. 成果と障害を独立稿・現行ノート・方針・STATEへ統合し、限定した必要検算、
   組版と表示確認を行って通常 commit/main push する。対象repoの保存を確認後、
   共有hubを更新する。人間の確認・形式証明・新規性確定・投稿は別の状態である。

## 現行定理の再検証

標数零の代数閉体上の標準14641型四次元二次AS正則代数について、通常の次数付き同型で飽和した関係六平面の被約閉包を扱う。 **全既約成分数は277**。次元24から15まで降順に **2、2、1、2、1、7、18、27、69、148** 成分である。 [主定理](../research/proofs/MODULI_COMPLETE.tex)

個別の族は台帳の `proof_label`、適用範囲は [モジュライノート](../research/MODULI.md)、証明書は [検証記録](../research/VALIDATION.md) を参照する。二つの群次元と商次元の照合は `python3 code/verify_moduli_component_census.py` で行う。

## 既存分類の記録と検証

分類本体の tasks、task_order、project_status=complete、next_task_id=null、
primary_goal=complete_classification と classification_first validator は維持する。
これらは既存分類キューの整合性を検査する記録で、現在の研究優先順位は
STATE.research_priority と active_workstream=moduli_components に置く。
既存927登録検証を削除・弱化せず、必要な依存だけ選択して実行する。
分類の記録は research_context.py --task GLOBAL-001 で明示して読む。
旧 research_cycle の分類キューを、新しいモジュライ課題が自動実行される仕組みとは扱わない。

主原稿は papers/as4.tex、モジュライの独立稿は papers/as4-moduli.tex。
未完の被覆・例外・特殊自己同型を捨てず、現在の正本だけから再開できる形に保つ。
通常の保存、公開範囲、固定資産、force push・Actions禁止は AGENTS.md に従う。
