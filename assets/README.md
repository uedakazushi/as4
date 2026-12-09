# 計算資産の選択取得

2026-12-01。非公開 as4-data の改変不可 Release から、必要な固定計算資産を元パスへ復元する。
初期 `core` と `tangent-open` は外部資産0件で、入力の取得認証は要求しない。
`READY` は選択した入力の充足だけを表し、数学的なPASSや完全分類を意味しない。

公表候補からの追試には、[非公開 Release から元495 Pfaffian の入力を選択取得する手順](../research/VALIDATION.md#七位相の495行を非公開releaseから選択取得する)と、[二つの証明書を空のディレクトリから再生成する手順](../research/VALIDATION.md#無限遠の証明書を空の環境から再生成する)がある。

## 公表前の全面移行

[実行指示](../prompts/ASSET_MIGRATION.md)と[分離計画](../research/notes/ASSET_SEPARATION_PLAN.md)を用いる。通常の研究開始では自動移管しない。移管完了は全対象bytesのremote readback、固定台帳、選択取得、依存保全、fresh clone実測で判定する。

## 通常の研究開始

as4のrootで実行する。各コマンドは標準ライブラリだけで動作する。

```sh
python3 scripts/assets.py plan --profile tangent-open
python3 scripts/assets.py check --profile tangent-open --json
```

`plan` は目録とファイルの有無・サイズだけを確認する。既存ファイルの内容hashは
検査しないため、表示するdownload量は未検査の既存資産も含む上限である。
`check` は**選択profileの全入力だけ**をSHA-256で検査する。どちらも取得や数学検証を実行しない。
表示された `commands` は、その後に必要なものだけ明示的に実行する。

不足時にだけ、対象profileを指定して復元する。

```sh
python3 scripts/assets.py fetch --profile PROFILE
python3 scripts/assets.py check --profile PROFILE --json
```

通常起動では大容量資産を取得しない。明示的な `make verify` は固定済みの全資産を準備してから元の検証を行う。変更や出力を正本と分離するため、書込みを伴う検証は独立した作業コピーで実行する。
未知のprofile、未登録の資産、欠落・破損・認証失敗は `BLOCKED_INPUT`、終了code 20になる。
`check` の失敗を数学的な反例・無進展・PASSに読み替えない。

元パスが分かる入力は固定lockを逆引きできる。例えば `python scripts/assets.py plan --path certificates/path.json.gz` を使う。複数パスは `--path` を繰り返す。分割の論理gzip名を選ぶと、本体のmanifestの全片を元パス・サイズ・SHA-256で引く。複数版が固定されているパスはprofileで版を指定する。選択元は登録済みのlockに限る。[移行時の棚卸し](migration/README.md)

検証器から初期候補を調べる場合は `python3 scripts/assets.py plan --validation VERIFY.py` を使う。同じスクリプトに複数の登録引数がある場合はコマンド全体を渡す。静的照合は出力や glob、子プロセスを含む。端末上の候補 ID と元のコマンドを確認し、確認済み profile または元パスで取得する。実行時依存を狭められない場合は `plan --all-assets` で必要上限を見てから `fetch --all-assets` を明示する。

代表 profile は `first-i-d4-certificate`（単一 gzip）、`first-i-pf495`（交代行列と全四片）、`first-i-h-closed`（親・hydration を含む914 pin）である。

## 二つのrepoと固定した目録

`assets/lock.json` は保管repo `uedakazushi/as4-data` と使用する資産の固定metadataを持つ。
`assets/profiles/*.json` は資産IDと関連コマンドだけを選ぶ。
as4-dataの `catalog.json` は登録済み資産の目録であり、大容量bytes自体をGitへ置かない。

as4-dataの位置は、`--data-root PATH`、環境変数 `AS4_DATA_ROOT`、as4の隣の
`as4-data/` の順で決まる。Cloud環境が異なる配置を使う場合は明示する。
catalogを読めたことと、private Releaseのbytesを取得できたことは別である。
JSONの `catalog.status` と `transport_verified` を確認する。
後者は**その呼出しでReleaseからbytesを取得し、hashを確認したときだけ**trueになる。

固定済み入力が元の相対pathに一致して存在する場合や、確認済みcacheから復元できる場合は、
local catalog・networkがなくても利用できる。存在するcatalogがpinと異なれば停止する。
初期profileが0件でも、別の検証の入力が全て揃っているとは限らない。

## 新しい必須データを登録するとき

1. 新しい計算出力を保存し、役割・必要な元path・依存する検証を確定する。
   正本の期待値を検証成功だけで自動更新しない。
2. as4-dataのREADMEに従い、独立した資産IDと確定したimmutable Releaseへ保存する。
   `scripts/catalog.py register` が既存添付を読み戻し、作成元bytesとの一致を検査してから
   local `catalog.json` へ登録する。register自体はuploadしない。
   確認済みcatalogを先にas4-dataへ通常commit・pushする。
3. as4からその登録を固定する。

   ```sh
   python3 scripts/assets.py pin --asset ASSET_ID --data-root ../as4-data
   ```

4. 対象profileの `assets` 配列へIDを追加し、plan、選択取得、check、必要な数学検証を行う。
   新しく準備した作業コピーでも実行側read権限による復元を確認する。
5. as4側のlock/profile/研究資料を通常commit・pushし、両repoへの反映を別々に確認する。

`pin` はlocal metadataの固定だけを行い、元ファイルを削除しない。
既存IDの異なるmetadataへの上書きは拒否する。新しい版は新しいIDで登録し、
必要なprofileを明示的に切り替える。同じprofileで一つの元pathを複数資産へ割り当てない。
旧ファイルと新pinのbytesが異なる場合も自動上書きせず、既存内容を保存・移動してから取得する。

## 取得と復元の契約

- Release ID・asset ID・byte size・SHA-256を固定し、`latest`や期限付きURLは保存しない。
- 単一fileまたはregular fileだけを収めたtar/tar.gzを扱う。tarのmember名は元のrepo相対path。
  余計なmember、欠落、重複、symlink/hardlink、絶対path・親への遡及を拒否する。
- 復元先は `certificates/`、`research_inputs/`、`research/experiments/`、`work/` に限る。
  元の `.parts.json` は本体に残し、全partをそれぞれ同一bytesで復元する。
- cacheは `${XDG_CACHE_HOME:-~/.cache}/as4/sha256/`。採用前にsizeとhashを検査し、
  cacheを再利用するときも再検査する。作業ファイルへは独立コピーを作り、cacheとinodeを共有しない。
- 既存の異なる内容や破損cacheは自動上書きしない。必要ならその内容を保存した上で明示的に除く。

取得認証は通常の `GH_TOKEN` / `GITHUB_TOKEN`、既存の `gh` login、またはCloudの
hostに限定したnetwork secretを利用する。connector接続だけからCLI認証があるとは推定しない。
資格情報・期限付きURLは表示・保存しない。APIのGETは `api.github.com`、redirectはHTTPSの
`release-assets.githubusercontent.com` / `objects.githubusercontent.com` 等の明示したhostだけを許可し、
別hostへAuthorizationやCookieを転送しない。新しいhostが必要なら、実際のGitHub仕様を確認して
取得器と環境の許可先を更新する。

今回のfixture試験は `python3 scripts/test_assets.py`。これはofflineの輸送・整合性試験であり、
private Releaseへのupload/download、Cloudの実認証、全数学検証の成功は証明しない。
