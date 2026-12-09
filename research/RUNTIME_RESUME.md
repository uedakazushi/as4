# 実行環境を再開するときの入口

更新: 2026-11-09 JST / v3。

[研究方針](plan_ja.tex)を最初に読み、[AGENTS.md](../AGENTS.md)、[STATE.json](STATE.json)、[HANDOFF.md](HANDOFF.md) から現在の課題と実行条件を確認する。

1. 現在の実行環境、作業ディレクトリ、未保存変更、実際の remote main を観測する。既存の変更を保護し、古い作業コピーを現在の main に上書きしない。
2. 必要な証明・入力・証明書が実際に利用可能か確認し、[README.md](../README.md) の手順で必要な環境を整える。認証・承認・sandbox・モデル設定は継承する。
3. STATE の next_task_id に対応する個別プロンプトから作業する。過去の接続障害、未保存の観察、実行結果が不明な処理は、現在の状態や検証済みの主張として扱わない。
4. 検証範囲と未解決箇所を明記し、現行の方針・ノート・論文・台帳・STATE・HANDOFF に必要な情報を反映する。

書込み先は uedakazushi/as4 の main、担当は一つ。実際に利用できる正規の CLI または接続済み GitHub の手段で保存し、リモート先端を確認する。PR・作業ブランチ・force push・GitHub Actions は使わない。

CLI ラッパー内では Git refs/index を変更せず、commit/push を外側に任せる。別の研究ループを内側から起動しない。時間・進捗の上限と中断時の checkpoint は AGENTS.md とラッパーの実行契約に従う。
