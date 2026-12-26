# ddbj-submission-tools

> **本ツールは beta 版です。不明点があれば dfast[@]ddbj.nig.ac.jp までお問い合わせください。**

DDBJ への登録を支援する Python ツール群。現在は塩基配列（nuc、MSS: Mass Submission System）の登録ファイルを生成・修正するツールと、DDBJ アカウントのログインツールがあります。BioProject・BioSample などの登録を支援するツールも今後加える予定です。

### 塩基配列（nuc）

| ツール | 概要 |
|---|---|
| **egapx2mss** | NCBI EGAPx の出力 (ASN.1形式) を DDBJ MSS形式 (.ann / .fa) に変換 |
| **mss_builder** | FASTA ファイルから DDBJ MSS形式ファイル (.ann / .fa) を生成 |
| **batch_wgs_builder** | 複数ゲノムの DDBJ MSS WGS/MAG-WGS 登録ファイルを一括生成 |
| **batch_replicon_builder** | オルガネラ・プラスミド・ウイルス・ファージの配列をまとめて 1 組の登録ファイルにする |
| **mss2ff** | MSS アノテーションファイルから DDBJ Flat File を生成 |
| **tsa2mss** | トランスクリプトーム (TSA) の FASTA から MSS 形式ファイルを生成 |
| **ann_meta** | .ann の COMMON・source などのメタデータを JSON で読み書き |
| **gff2mss** | 正準 INSDC GFF3 + FASTA から MSS 形式ファイルを生成 |
| **ann_fix** | ddbj-validator の指摘を .ann 上で解消 |
| **gff_from_tool** / **gff_normalize** / **gff_repair** / **gff_validate** / **gff_rename_ids** / **gff_check_accessions** / **gff_set_product** / **flatfile2gff** | GFF3 の変換・正準化・修復・検証（[GFF3 ツール](#gff3-ツール)） |

\* **mss_builder**、**batch_wgs_builder**、**batch_replicon_builder** には生物学的注釈 (CDSなどの遺伝子アノテーション情報) を行う機能はありません。塩基配列のみを登録するためのファイルを生成します。

#### スクリプト（python -m）

単機能の検査・修正・参照用スクリプト。コマンドとしては入らないので、`python -m ddbj_submission_tools.nuc.<名前>` で実行する（使い方は `--help`）。Claude Code のプラグインで入れた場合は `ddbj-tools-python -m ddbj_submission_tools.nuc.<名前>`。

| 名前 | 用途 |
|---|---|
| `check.assembly_gap` | FASTA の N の連続と assembly_gap を照合する。ギャップの長さの分布から estimated_length（known / unknown）を提案する |
| `check.mat_peptide` | mat_peptide を、それが属する CDS と照らして確かめる |
| `check.short_complete_cds` | 指定したアミノ酸長より短い complete の CDS を挙げる |
| `check.strain` | 保存機関のコードで始まる strain を確かめる（NCBI の `coll_dump.txt` を `--coll-dump` で渡す） |
| `check.rrna` / `check.trna` | rRNA・tRNA の配列を FASTA で取り出し、名前を確かめる |
| `check.review` | .ann を見直し、確かめるべき項目を挙げる |
| `check.ann_set` | 1 件の登録に属する複数の .ann をまとめて要約する |
| `fix.assembly_gap` | assembly_gap のない N の連続に assembly_gap を足す |
| `fix.edit` | JSON の規則で .ann をまとめて編集する |
| `fix.partial_ends` | 開始/終止コドンのない CDS の端と、CDS と同じ位置で終わる mRNA の端を partial（`<` `>`）にする。コドンは transl_table（なければ 1）による |
| `fix.derivable_features` | 真核生物の核ゲノムで、mRNA と CDS から導ける exon・intron・5'UTR・3'UTR を削除する（記載しても誤りではないので、登録者に確かめてから使う。ウイルス・オルガネラは対象外） |
| `fix.empty_qualifier` | qualifier のない feature 行に一時的な qualifier を入れる・外す |
| `inspect.cds_seq` / `inspect.region` | CDS（翻訳も可）・任意の位置の配列を取り出す |
| `inspect.cds_locus_tag` | entry の CDS を位置と locus_tag の一覧にする |
| `inspect.source_location` / `inspect.source_organism` | entry の source の位置・organism を出す |
| `inspect.submitter` | COMMON の SUBMITTER（ab_name か email）を出す |

### 共通

| ツール | 概要 |
|---|---|

> English documentation is available in the [second half of this page](#english).

---

## 目次

- [インストール](#インストール)
- [GFF3 ツール](#gff3-ツール)
- [gff2mss の使い方](#gff2mss-の使い方)
  - [設定ファイル（--mss-config）](#設定ファイル--mss-config)
- [egapx2mss の使い方](#egapx2mss-の使い方)
  - [基本的な使い方](#基本的な使い方)
  - [オプション一覧](#オプション一覧)
  - [.tbl / .fa から直接変換する](#tbl--fa-から直接変換する)
  - [common JSON ファイル](#common-json-ファイル)
  - [Sequence role ファイル (--sequence_roles)](#sequence-role-ファイル---sequence_roles)
  - [注意点](#注意点)
- [mss_builder の使い方](#mss_builder-の使い方)
  - [基本的な使い方](#基本的な使い方-1)
  - [オプション一覧](#オプション一覧-1)
  - [WGS モードと染色体モード](#wgs-モードと染色体モード)
- [tsa2mss の使い方](#tsa2mss-の使い方)
- [batch_wgs_builder の使い方](#batch_wgs_builder-の使い方)
  - [基本的な使い方](#基本的な使い方-2)
  - [オプション一覧](#オプション一覧-2)
  - [TSV ファイルの形式](#tsv-ファイルの形式)
  - [common JSON ファイル](#common-json-ファイル-1)
  - [登録カテゴリ (_submission_category)](#登録カテゴリ-_submission_category)
- [batch_replicon_builder の使い方](#batch_replicon_builder-の使い方)
- [mss2ff の使い方](#mss2ff-の使い方)
  - [基本的な使い方](#基本的な使い方-3)
  - [オプション一覧](#オプション一覧-3)

---

## インストール

```bash
git clone https://github.com/ddbj/ddbj-submission-tools.git
cd ddbj-submission-tools
pip install -e .
```

Python 3.11 以上が必要です。コンテナを使う場合（`<version>` はリリースのタグから `v` を除いたもの、例 `0.1.0`）:

```bash
podman pull ghcr.io/ddbj/ddbj-submission-tools:<version>
podman run --rm -it -v $(pwd):/data ghcr.io/ddbj/ddbj-submission-tools:<version>
```

手元でビルドする場合は `podman build -t ddbj-submission-tools .`

## GFF3 ツール

各ツールのオプションは `<コマンド> --help` を参照してください。

| コマンド | 概要 |
|---|---|
| `gff_from_tool <tool> <input>` | 遺伝子予測ツール（augustus、braker、helixer、liftoff、maker など）の GFF/GTF を標準的な gene/mRNA/CDS の GFF3 に変換。対応ツールは引数なしで実行すると表示 |
| `gff_normalize` | INSDC 準拠の正準 GFF3 に整える |
| `gff_repair` | CDS の内部終止コドンなどを修復する |
| `gff_validate` | INSDC / SO のプロファイルで検査する |
| `gff_rename_ids --gff A.gff3 B.gff3 --out merged.gff3 --map map.tsv` | 複数の GFF3 をまとめ、ID を `chr1_gene12-mRNA2-exon3` の形に付け直す。番号は gene が配列ごとに座標の順、その下は親ごとに転写の向きの順。1 つの mRNA の CDS の行はすべて同じ ID（`...-CDS1`）。書き換えるのは ID・Parent・Derives_from だけ。`--map` は新旧 ID の対応表（TSV） |
| `gff_check_accessions A.gff3 ...` | ID・Name・Dbxref に他のデータベース（RefSeq、Ensembl、INSDC、UniProt、NCBI Gene の LOC など）のアクセッションがないか調べ、TSV で出す。見つかれば終了コード 1 |
| `gff_set_product --gff in.gff3 --table products.tsv --out out.gff3` | 一覧表（2 列の TSV：ID、product）の product を GFF3 に書き込む。INSDC の GFF と同じく CDS に入れる。ID は CDS・転写産物・gene のどれでもよく、その下のすべての CDS に入る（CDS のない tRNA・rRNA などはその feature 自身）。より詳しい ID の値が優先。GFF にない ID と ASCII でない product は標準エラーに出し、終了コード 1。`gff_rename_ids` の前に使う |
| `flatfile2gff` | DDBJ フラットファイルを GFF3 に変換する |

---

## gff2mss の使い方

正準化した GFF3（gene → mRNA → CDS/exon）と FASTA から、DDBJ MSS 形式の `.ann` / `.fasta` を作ります。各オプションは `gff2mss --help` を参照してください。

- メタデータ（COMMON、source、assembly_gap、TOPOLOGY）の扱いは **mss_builder と同じ**です。common JSON（[common JSON ファイル](#common-json-ファイル)）と、染色体などがあれば sequence role ファイル（[Sequence role ファイル](#sequence-role-ファイル---sequence_roles)）を渡します。sequence role ファイルがない、またはすべて `unplaced` のときは WGS として、source を COMMON に 1 つ置きます
- 注釈の変換方法だけを `--mss-config` の TOML に書きます
- 遺伝子予測ツールの出力は、先に `gff_from_tool` → `gff_normalize` で正準 GFF3 にします（[GFF3 ツール](#gff3-ツール)）

### 基本的な使い方

```bash
# 例（examples/gff2mss/）
gff2mss --gff examples/gff2mss/citrus.gff3 --fasta examples/gff2mss/citrus.fasta \
        --mss-config examples/gff2mss/mss.toml --common examples/gff2mss/common.json \
        --out out/citrus
# → out/citrus.ann と out/citrus.fasta

# 染色体・オルガネラがある場合
gff2mss ... --sequence_roles sequence_roles.tsv --out out/genome
```

### 設定ファイル（--mss-config）

| セクション | キー | 既定値 | 意味 |
|---|---|---|---|
| `[locus_tag]` | `prefix` | （必須） | locus_tag の接頭辞（BioProject で登録したもの）。GFF に `locus_tag` があればそれを使う |
| | `width` / `start` / `step` | `6` / `10` / `10` | 番号の桁数、最初の番号、増分（`CIT_000010`、`CIT_000020` …） |
| `[cds]` | `transl_table` | `1` | 遺伝暗号表 |
| `[product]` | `default` | `hypothetical protein` | GFF に product がないときの値 |
| | `map` | なし | 2 列の TSV（CDS・mRNA・gene の ID、product）。GFF の値より優先。GFF の product は CDS、mRNA の順に使う（`gff_set_product` で GFF に入れてもよい） |
| `[transcript]` | `mode` | `nonredundant` | `minimal`：遺伝子ごとに最初の転写産物だけ／`nonredundant`：mRNA はすべて、同じ CDS は 1 つにまとめる／`full`：mRNA ごとに CDS も出す |
| | `emit_mrna` | `true` | `false` で mRNA を出さず CDS だけにする（原核生物、オルガネラ） |
| | `emit_intron` | `false` | `true` で GFF の intron を書く（遺伝子の locus_tag を付ける）。intron は mRNA と CDS の join で表されるので、特別な理由がなければ不要。exon は書かない |

`[source]` と `[assembly_gap]` は使いません（書かれていると警告を出します）。common JSON の `SOURCE`、`ASSEMBLY_GAP` に書いてください。

### 警告（`[gff2mss] WARNING ...` / `ERROR ...`）

上の例を実行すると、次の警告が出ます。

```
[gff2mss] WARNING root-ignored: BDQV01000200.1: ignored 1 root feature(s) of type(s) ['region']; only gene/RNA roots are converted
```

| コード | 意味 | 対応 |
|---|---|---|
| `root-ignored`（型が `region`） | 配列全体を表す `region` は変換しない。source は common JSON から作る | 不要 |
| `root-ignored`（それ以外の型） | 遺伝子・RNA 以外を親とする feature は変換されず、`.ann` に入らない | GFF を `gff_normalize` で直すか、その feature が要らないことを確かめる |
| `missing-sequence`（ERROR） | GFF の seqid が FASTA にない。その配列の feature は入らない | GFF と FASTA の配列名をそろえる |
| `moved-to-common` | TOML に `[source]` か `[assembly_gap]` がある | common JSON の `SOURCE`、`ASSEMBLY_GAP` に移す |
| `unknown-config-key` | TOML に知らないセクションがある | 綴りを確かめる |

common JSON や sequence role ファイルが読めないときは、`Error: failed to load ...` と出して終了します（mss_builder と同じ）。

---

## egapx2mss の使い方

NCBI EGAPx が出力する ASN.1 ファイルを DDBJ MSS 形式の `.ann` / `.fa` ファイルに変換します。

### 基本的な使い方

```bash
# 通常変換（出力は input.ann / input.fa）
egapx2mss input.asn --common examples/egapx2mss/common_example.json

# 出力ディレクトリとファイル名を指定
egapx2mss input.asn \
  --common examples/egapx2mss/common_example.json \
  --outdir results/ \
  --prefix output
```

デフォルトでは入力ファイルと同じディレクトリに、入力ファイル名（拡張子なし）をプレフィックスとして出力します。
上記2番目の例では `results/output.ann` と `results/output.fa` が生成されます。

### オプション一覧

| オプション | 説明 |
|---|---|
| `input` | 入力 ASN.1 ファイル (.asn)。`--tbl` と `--fsa` を両方指定する場合は省略可 |
| `-o`, `--outdir` | 出力先ディレクトリ（存在しない場合は自動作成。デフォルト: 入力ファイルと同じディレクトリ） |
| `-p`, `--prefix` | 出力ファイルのベースネーム（ディレクトリ区切り文字不可。デフォルト: 入力ファイルのベースネーム） |
| `--common` | 共通メタデータ JSON ファイル（DBLINK, SUBMITTER, REFERENCE 等） |
| `--submission_category` | 登録カテゴリ（`WGS`, `GNM`, `MAG-WGS` 等）。JSON の `_submission_category` を上書き（後述） |
| `--sequence_roles` | Sequence role ファイル TSV（後述）。旧名 `--chromosomes` も互換のため受け付けます |
| `--bin-dir` | asn2gb / asn2fsa バイナリの保存ディレクトリ（デフォルト: リポジトリ直下の `bin/`。コンテナでは `/app/bin`） |
| `--add_gene` | gene feature も出力する（DDBJ では gene feature を使わないため、既定では出力しない。locus_tag と gene は mRNA・CDS などの子 feature に残る） |
| `--locus-tag-prefix PREFIX` | EGAPx で付けた locus_tag の prefix を置き換える（例 `egapxtmp_000010` → `PREFIX_000010`）。英字で始まる英数字 3〜12 文字 |
| `--keep-tmp` | 中間ファイル (.tbl, raw FASTA) を削除せず保持する |
| `--tbl` | 既存の NCBI feature table (.tbl) を直接指定（step 1/3 をスキップ） |
| `--fsa` | 既存の FASTA ファイル (.fa/.fsa) を直接指定（step 2/3 をスキップ） |
| `--preconvert-only` | step 1/3・2/3 のみ実行して終了（.tbl と .fa を生成） |

### .tbl / .fa から直接変換する

`--tbl` と `--fsa` を両方指定すると、ASN.1 ファイルを省略して既存の中間ファイルから step 3/3（MSS アノテーション変換）のみ実行できます。
この場合 `asn2gb` / `asn2fsa` のダウンロード・実行は不要です。

```bash
# step 3/3 だけ実行（既存の .tbl と .fa を使用）
egapx2mss --tbl input.tbl --fsa input.fa \
  --common common_example.json \
  --outdir results/ --prefix output
```

また、`--preconvert-only` を使うと step 1/3・2/3 だけ実行して止めることができます。

```bash
# step 1/3・2/3 だけ実行（.tbl と .fa を生成して終了）
egapx2mss input.asn --preconvert-only --outdir tmp/
```

同じ入力に対して再実行した場合、既に生成済みの `.tbl` や `.fa` が存在するステップは自動的にスキップされます。

### common JSON ファイル

`--common` で指定する JSON ファイルには、登録者情報・文献情報・BioProject/BioSample リンク等を記述します。
`DBLINK.project` と `DBLINK.sample` は必須です。

```json
{
    "DBLINK": {
        "project": "PRJD000001",
        "sample": "SAMD000001",
        "DRA": ["DRA000001"]
    },
    "SUBMITTER": {
        "ab_name": ["Mishima,T.", "Mishima,H.", "Smith,J."],
        "contact": "Taro Mishima",
        "email": "xxx@ddbj.nig.ac.jp",
        "institute": "National Institute of Genetics",
        "country": "Japan",
        "city": "Mishima",
        "street": "1111 Yata",
        "zip": "411-8540"
    },
    "REFERENCE": [{
        "title": "Genome sequencing of ...",
        "ab_name": ["Mishima,T.", "Mishima,H."],
        "status": "Unpublished",
    }],
    "SOURCE": {
        "organism": "Brassica rapa",
        "mol_type": "genomic DNA",
        "cultivar": "NAPPA",
        "collection_date": "2025-05-13",
        "geo_loc_name": "Japan:Shizuoka, Mishima"
    },
    "SOURCE_IDENTIFIER": "cultivar",
    "ASSEMBLY_GAP": [
        {
            "enabled": true,
            "linkage_evidence": "proximity ligation",
            "min_gap_length": 100,
            "max_gap_length": 100,
            "gap_type": "within scaffold",
            "estimated_length": "unknown"
        },
        {
            "enabled": true,
            "linkage_evidence": "paired-ends",
            "min_gap_length": 10,
            "gap_type": "within scaffold",
            "estimated_length": "known"
        }
    ]
}
```

- JSON5 スタイルの末尾カンマ (trailing comma) が使えます
- サンプルファイル: [examples/egapx2mss/common_example.json](examples/egapx2mss/common_example.json)

#### _submission_category

`_submission_category` キーで登録カテゴリを指定すると、そのカテゴリに応じた DATATYPE / DIVISION / KEYWORD が自動注入され、必要な source qualifier が不足している場合には警告が表示されます。

```json
{
    "_submission_category": "GNM",
    ...
}
```

コマンドラインオプション `--submission_category` を指定すると、JSON の値を上書きできます。
対応カテゴリの一覧は [登録カテゴリ一覧](#登録カテゴリ-_submission_category) を参照してください。

#### DATE（公開予定日）

公開予定日を指定するときは `DATE` の `hold_date` に `YYYYMMDD` 形式で書きます。書かなければ、登録の処理が済みしだい公開されます。

```json
{
    "DATE": {"hold_date": "20271231"}
}
```

#### SOURCE セクション

`SOURCE` に記載した qualifier がそのまま source フィーチャーに書き込まれます。

`SOURCE_IDENTIFIER` には、SOURCE 内に記載した qualifier のうち、**種内での個体を識別する名称**として用いるものを指定します。
登録後の公開ファイルの DEFINITION 行に反映され、たとえば `"SOURCE_IDENTIFIER": "cultivar"` と指定した場合、
`Brassica rapa NAPPA DNA, chromosome 1, complete sequence.` のような形式で生物名に続けて記載されます。
旧名 `INFRASPECIFIC_NAME_MODIFIER` も後方互換性のため引き続き受け付けます。

#### ASSEMBLY_GAP セクション

連続する N 塩基を自動検出し、`assembly_gap` フィーチャーとしてアノテーションファイルに記載します。
`ASSEMBLY_GAP` は **配列（配列形式）** で記載し、複数のルールを優先順に指定できます。
各 N-run に対して、リストの先頭から順に条件を照合し、最初にマッチしたルールが適用されます。
結果は座標順に出力されます。

各ルールのフィールド:

| フィールド | 必須 | デフォルト | 説明 |
|---|---|---|---|
| `enabled` | — | `true` | `false` にするとこのルールをスキップ |
| `linkage_evidence` | ✓ | — | ギャップ導入の根拠（下表参照） |
| `min_gap_length` | — | `10` | アノテーション対象の最小ギャップ長 |
| `max_gap_length` | — | 上限なし | アノテーション対象の最大ギャップ長 |
| `gap_type` | — | 推奨値 | `gap_type` qualifier の値 |
| `estimated_length` | — | 推奨値 | `estimated_length` qualifier の値（`known` または `unknown`） |

`gap_type` と `estimated_length` を省略した場合は `linkage_evidence` に応じた推奨値が自動設定されます:

| linkage_evidence | gap_type | estimated_length |
|---|---|---|
| `paired-ends` | within scaffold | known |
| `proximity ligation` | within scaffold | unknown |
| `align genus` | within scaffold | unknown |

`linkage_evidence` に指定できる値:

| 値 | 用途 |
|---|---|
| `paired-ends` | ペアエンドリードによるスキャフォールディング |
| `proximity ligation` | Hi-C を用いたスキャフォールディング |
| `align genus` | 同属の近縁種ゲノムへのアラインメントで決定 |
| `align xgenus` | 属をまたぐ近縁種ゲノムへのアラインメントで決定 |
| `align trnscpt` | トランスクリプトのアラインメントで決定 |
| `map` | 遺伝地図・物理マップ等をもとに決定 |
| `within clone` | クローン内配列から決定 |
| `clone contig` | クローンコンティグから決定 |
| `strobe` | ストローブリードによるスキャフォールディング |
| `unspecified` | 上記以外 / 不明 |

**記載例（Hi-C スキャフォールディング + ペアエンドの2ルール）:**

```json
"ASSEMBLY_GAP": [
    {
        "enabled": true,
        "linkage_evidence": "proximity ligation",
        "min_gap_length": 100,
        "max_gap_length": 100,
        "gap_type": "within scaffold",
        "estimated_length": "unknown"
    },
    {
        "enabled": true,
        "linkage_evidence": "paired-ends",
        "min_gap_length": 10,
        "gap_type": "within scaffold",
        "estimated_length": "known"
    }
]
```

この例では、長さ 100 の N-run には最初のルール (`unknown`) が適用され、
長さ 10〜99 の N-run には2番目のルール (`known`) が適用されます。
長さ 9 以下の N-run はどのルールにもマッチしないためアノテーションされません。

### Sequence role ファイル (--sequence_roles)

ゲノムアセンブリの配列を染色体・オルガネラ・プラスミド・セグメント・unplaced に分類するための5列タブ区切りファイル（通称 `sequence_roles.tsv`）です。
以前は「染色体テーブル」と呼ばれており、オプションも `--chromosomes` でした。旧名は互換のため引き続き受け付けます。

```
# seq_id    type          seq_name       status    topology
Chr1        chromosome    1              complete  linear
ChrM        organelle     mitochondrion  complete  circular
scaffold001 unplaced                     partial   linear
```

| 列 | 内容 |
|---|---|
| seq_id | FASTA ヘッダーの配列 ID |
| type | `chromosome` / `organelle` / `plasmid` / `segment` / `unplaced` |
| seq_name | 染色体番号やオルガネラ名。`plasmid`、および submission 全体で2件以上ある `chromosome` / `segment` では必須（空欄はエラーになります）。単一 chromosome・単一 segment・unplaced では空でも可 |
| status | `complete` / `partial` |
| topology | `linear` / `circular` |

- 省略した場合、全配列が unplaced として扱われ WGS モードで出力されます
- `#` で始まる行はコメントとして無視されます
- source の ff_definition（DEFINITION 行）は DDBJ MSS のメタ記法（`@@[qualifier_name]@@`）を使ったテンプレートとして出力され、登録時に同じ source フィーチャーの qualifier 実値に展開されます
- `segment`（分節ゲノムのセグメント）は、submission 全体で `segment` が1件のみの場合は `complete genome` / `partial genome`（source に `/segment` は付与されない）、複数件ある場合は `segment @@[segment]@@, complete sequence` / `segment @@[segment]@@, unlocalized sequence @@[entry]@@`（source に `/segment` を付与）として出力されます
- type / count / status ごとの ff_definition の完全な決定テーブルは以下のとおりです。`{P}` = `@@[organism]@@ @@[{source_identifier}]@@`（`source_identifier`＝`SOURCE_IDENTIFIER` の qualifier 名。空/None なら `@@[organism]@@` のみ）、`{mol}` は mol_type 由来の具体値（DNA / RNA / tRNA / rRNA / mRNA）:

| type | count | status | ff_definition |
|------|-------|--------|---------------|
| unplaced（entry=None） | — | is_wgs=true | `{P} {mol}, @@[submitter_seqid]@@` |
| unplaced（entry=None） | — | is_wgs=false | `{P} {mol}, unplaced sequence @@[entry]@@` |
| chromosome | count==1 | complete | `{P} {mol}, chromosome, complete genome` |
| chromosome | count≥2 | complete | `{P} {mol}, chromosome @@[chromosome]@@, complete sequence` |
| chromosome | count==1 | partial | `{P} {mol}, chromosome, partial genome` |
| chromosome | count≥2 | partial | `{P} {mol}, chromosome @@[chromosome]@@, unlocalized sequence @@[entry]@@` |
| organelle | — | complete | `{P} {organelle_code} {mol}, complete genome` |
| organelle | — | partial | `{P} {organelle_code} {mol}, partial genome` |
| plasmid | — | complete | `{P} plasmid @@[plasmid]@@ {mol}, complete sequence` |
| plasmid | — | partial | `{P} plasmid @@[plasmid]@@ {mol}, partial sequence` |
| segment | count==1 | complete | `{P} {mol}, complete genome` |
| segment | count==1 | partial | `{P} {mol}, partial genome` |
| segment | count≥2 | complete | `{P} {mol}, segment @@[segment]@@, complete sequence` |
| segment | count≥2 | partial | `{P} {mol}, segment @@[segment]@@, unlocalized sequence @@[entry]@@` |
| その他（未知 type） | — | — | `{P} {mol}, @@[entry]@@` |

  - `@@[chromosome]@@` / `@@[plasmid]@@` / `@@[segment]@@` を出力する分岐（chromosome count≥2 / plasmid / segment count≥2）では `seq_name` が必須で、空だと `ValueError` になります。
  - `{organelle_code}` は `/organelle` 値を DEFINITION 用の形容詞形に変換した値（`mitochondrion`→`mitochondrial`、`plastid:chloroplast`→`chloroplast` 等）で、これはメタ記法化しません。

### 注意点

#### asn2gb / asn2fsa バイナリの自動ダウンロード

`egapx2mss` は内部で NCBI の `asn2gb` および `asn2fsa` コマンドを使用します。
これらのバイナリは初回実行時に NCBI のFTPサーバーから自動でダウンロードされ、
`--bin-dir` で指定したディレクトリ（デフォルト: `bin/`）にキャッシュされます。

- macOS: `asn2gb.mac`, `asn2fsa.mac`
- Linux: `asn2gb.linux64`, `asn2fsa.linux64`

#### バイナリの有効期限

NCBI の `asn2gb` / `asn2fsa` には **利用期限**があります。
期限切れのバイナリを実行すると空の出力が返ります。
`egapx2mss` はこれを検出した場合、自動で最新版を再ダウンロードして1回リトライします。
リトライ後も失敗する場合は入力ファイルが正しい ASN.1 形式か確認してください。

#### catenated ASN.1 ファイル

EGAPx が出力する ASN.1 ファイルには複数の `Seq-entry ::=` ブロックが連結されています。
`asn2gb` はこの形式に対応していますが、`asn2fsa` は非対応のため、
`egapx2mss` が内部でブロックごとに一時ファイルへ分割して処理します。

---

## mss_builder の使い方

FASTA ファイルから DDBJ MSS 形式の `.ann` / `.fa` ファイルを生成します。
遺伝子アノテーションを含まない WGS コンティグ登録や、染色体・オルガネラを指定した complete genome 登録に使用します。

### 基本的な使い方

```bash
# WGS 登録（全配列を unplaced コンティグとして扱う）
mss_builder genome.fa --common examples/mss_builder/common_example.json

# 出力ディレクトリとファイル名を指定
mss_builder genome.fa \
  --common examples/mss_builder/common_example.json \
  --outdir results/ --prefix output

# Complete genome 登録（sequence role ファイルを指定）
mss_builder genome.fa \
  --common examples/mss_builder/common_example.json \
  --sequence_roles sequence_roles.tsv \
  --outdir results/ --prefix output
```

### オプション一覧

| オプション | 説明 |
|---|---|
| `input` | 入力 FASTA ファイル (.fa / .fasta) |
| `-o`, `--outdir` | 出力先ディレクトリ（存在しない場合は自動作成。デフォルト: 入力ファイルと同じディレクトリ） |
| `-p`, `--prefix` | 出力ファイルのベースネーム（ディレクトリ区切り文字不可。デフォルト: 入力ファイルのベースネーム） |
| `--common` | 共通メタデータ JSON ファイル（egapx2mss と同形式） |
| `--submission_category` | 登録カテゴリ（`WGS`, `GNM`, `MAG-WGS` 等）。JSON の `_submission_category` を上書き（後述） |
| `--sequence_roles` | Sequence role ファイル TSV（省略時は WGS モード）。旧名 `--chromosomes` も互換のため受け付けます |

common JSON の形式は [egapx2mss と同じ](#common-json-ファイル)です。
`DBLINK.project` と `DBLINK.sample` が必須です。

### WGS モードと染色体モード

**WGS モード**（`--sequence_roles` 省略時。旧名 `--chromosomes` も同義）:

- source フィーチャーを COMMON ブロックに `@@[entry]@@` メタ記法で記載
- 各エントリには `assembly_gap` フィーチャーのみ記載

**染色体モード**（`--sequence_roles` 指定時。旧名 `--chromosomes` も同義）:

- 各エントリに独立した source フィーチャーを記載
- Sequence role ファイルの `type` / `seq_name` / `status` / `topology` を反映

---

## tsa2mss の使い方

トランスクリプトームアセンブリの FASTA と common JSON から、TSA（Transcriptome Shotgun Assembly）の MSS 登録ファイル（`.ann` / `.fa`）を作ります。
対応するのは READ ARCHIVE（DRA/SRA の Run）を DBLINK で引用する TSA だけです。EST を PRIMARY 行で引用する TSA には対応していません。
`--meta` を付けるとメタトランスクリプトームアセンブリとして扱います。

```bash
tsa2mss transcripts.fa --common examples/tsa2mss/common_tsa.json -o out/ -p tsa
tsa2mss transcripts.fa --common examples/tsa2mss/common_meta_tsa.json --meta -o out/ -p meta_tsa
```

| オプション | 説明 |
|---|---|
| `input` | 入力 FASTA（各配列は転写方向 5'→3' に揃えておく） |
| `-o/--outdir`, `-p/--prefix` | 出力先・ベースネーム（mss_builder と同じ） |
| `--common JSON` | 必須。DBLINK, SUBMITTER, REFERENCE, ST_COMMENT, SOURCE, ASSEMBLY_GAP など |
| `--meta` | メタトランスクリプトーム。KEYWORD `ENV` と `/environmental_sample` を付与（DIVISION は TSA のまま） |

出力内容:

- `DIVISION` は `TSA`、`KEYWORD` は `TSA` と `Transcriptome Shotgun Assembly`（`--meta` 時は `ENV` を追加）
- source は COMMON に 1 つ（`1..E`、`submitter_seqid` は `@@[entry]@@`）。`mol_type` を省略すると `transcribed RNA` になる
- 必須項目（無ければ警告を出し、空値で出力）: DBLINK `sequence read archive`、SOURCE `geo_loc_name`・`collection_date`（`--meta` 時は `isolation_source` も）、ST_COMMENT（tagset_id `Assembly-Data`）`Assembly Method`・`Sequencing Technology`（`Coverage`・`Assembly Name` は任意。`Assembly Method` はバージョンを ` v. ` の直後に書く、複数シークエンサーは `; ` 区切り）
- 推奨: SOURCE に `tissue_type`, `dev_stage`, `sex` または `mating_type`（条件の異なる試料を混ぜたアセンブリでは付けない）
- N の連続が 6 塩基以上ある場合は `ASSEMBLY_GAP` を設定して assembly_gap を付ける（例: `linkage_evidence: paired-ends`, `min_gap_length: 6`）。TSA では `estimated_length` を `unknown` にできないため、`unknown` になる設定（`align genus` など）はエラーで終了する

---

## batch_wgs_builder の使い方

サンプルリスト TSV と common JSON を入力とし、複数ゲノムの DDBJ MSS WGS/MAG-WGS 登録ファイル（`.ann` / `.fa`）を一括生成します。

### 基本的な使い方

```bash
# WGS 一括生成
batch_wgs_builder sample_list_WGS.tsv \
  --common examples/batch_wgs_builder/common_example.json \
  --out-dir output_dir

# MAG-WGS を含む場合（TSV 内の _submission_category 列または --submission_category で指定）
batch_wgs_builder sample_list_MAG-WGS.tsv \
  --common examples/batch_wgs_builder/common_example.json \
  --out-dir output_dir
```

出力ファイルは `{biosample}_{SOURCE_IDENTIFIER の値}.ann` / `.fa` という名前になります。共通 JSON の `SOURCE_IDENTIFIER` に指定した qualifier（`strain`、`cultivar` など）の値を使います。`SOURCE_IDENTIFIER` が無いときは `strain`、無ければ `isolate` の値を使い、その行に値が無ければ `NO_IDENTIFIER` になります。

### オプション一覧

| オプション | 省略形 | 説明 |
|---|---|---|
| `tsv` | — | サンプルリスト TSV（必須） |
| `--common` | `-m` | 共通メタデータ JSON ファイル |
| `--out-dir` | `-o` | 出力ディレクトリ（デフォルト: `.`） |
| `--hold-date` | `-H` | 公開保留日（YYYYMMDD 形式） |
| `--submission_category` | — | 登録カテゴリ（`WGS`, `MAG-WGS` 等）。JSON および TSV 各行の `_submission_category` を一括上書き |

### TSV ファイルの形式

ヘッダー行が2行あります。1行目がフィーチャー名、2行目が qualifier 名に対応します。

```
_           DBLINK    DBLINK      DBLINK                  ST_COMMENT        ...  source    source  ...  COMMENT
_file_path  project   biosample   sequence read archive   Assembly Method   ...  organism  strain  ...  line
path/to/genome.fa.gz  PRJDB99999  SAMD999997  DRR999997  Skesa v. 1.0      ...  Homo sapiens  HG001  ...  Comment text
```

| 列ヘッダー (行1 / 行2) | 内容 |
|---|---|
| `_` / `_file_path` | FASTA ファイルへのパス（必須） |
| `_` / `_submission_category` | 登録カテゴリ（`WGS`, `MAG-WGS` 等。省略時は `WGS`。後述） |
| `DBLINK` / `project` | BioProject ID |
| `DBLINK` / `biosample` | BioSample ID |
| `DBLINK` / `sequence read archive` | DRA アクセッション（`;` 区切りで複数指定可） |
| `ST_COMMENT` / `Assembly Method` 等 | Genome-Assembly-Data の qualifier |
| `source` / `organism` 等 | source フィーチャーの qualifier |
| `COMMENT` / `line` | COMMENT ブロックの内容（`;` 区切りで複数行） |

- サンプルファイル: [examples/batch_wgs_builder/sample_list_WGS.tsv](examples/batch_wgs_builder/sample_list_WGS.tsv)

### common JSON ファイル

SUBMITTER, REFERENCE, ASSEMBLY_GAP, SOURCE_IDENTIFIER など、全サンプルに共通するメタデータを記載します。
DBLINK や source フィーチャーの情報は TSV で指定するため **DBLINK は不要**ですが、
共通値を書いておくことも可能で、その場合は TSV の値で上書きされます。

```json
{
    "SUBMITTER": {
        "ab_name": ["Suzuki,K.", "Doe,J."],
        "contact": "Jane Doe",
        "email": "xxx@ddbj.nig.ac.jp",
        "institute": "National Institute of Genetics",
        "country": "Japan",
        "city": "Mishima",
        "street": "Yata 1111",
        "zip": "411-8540"
    },
    "REFERENCE": [{
        "ab_name": ["Suzuki,K.", "Doe,J."],
        "status": "Unpublished",
        "title": "Genome sequences for ..."
    }],
    "SOURCE_IDENTIFIER": "strain",
    "ASSEMBLY_GAP": [
        {
            "enabled": true,
            "linkage_evidence": "paired-ends",
            "min_gap_length": 10,
            "gap_type": "within scaffold",
            "estimated_length": "known"
        }
    ]
}
```

`ASSEMBLY_GAP` の詳細は [egapx2mss の ASSEMBLY_GAP セクション](#assembly_gap-セクション)を参照してください。

- サンプルファイル: [examples/batch_wgs_builder/common_example.json](examples/batch_wgs_builder/common_example.json)

### 登録カテゴリ (_submission_category)

登録カテゴリは以下の3か所で指定できます（優先度は上から高い順）:

1. **CLI オプション** `--submission_category CATEGORY` — TSV・JSON の値を一括上書き
2. **TSV** の `_submission_category` 列 — 行ごとに指定（`batch_wgs_builder` のみ）
3. **common JSON** の `_submission_category` キー — JSON 内のデフォルト値

カテゴリを指定すると、DATATYPE / DIVISION / KEYWORD が自動注入されます。
必須フィールドが不足している場合は実行時に警告が表示され、空値で補完されます。

| カテゴリ | DATATYPE | DIVISION | 主な KEYWORD | source_identifier | 主な用途 |
|---|---|---|---|---|---|
| （未指定） | — | — | — | — | カテゴリなし |
| `GNM` | — | — | — | — | コンプリートゲノム |
| `WGS` | WGS | — | WGS, STANDARD_DRAFT | — | ドラフトゲノム（WGS） |
| `ENV` | — | ENV | ENV | — | 環境 DNA |
| `MAG` | — | ENV | ENV, MAG, Metagenome Assembled Genome | `isolate` | MAG（コンプリートゲノム） |
| `MAG-WGS` | WGS | ENV | ENV, MAG, Metagenome Assembled Genome, WGS, STANDARD_DRAFT | `isolate` | MAG（ドラフトゲノム） |
| `TSA` | — | TSA | TSA, Transcriptome Shotgun Assembly | — | Transcriptome Shotgun Assembly |
| `TSA-ENV` | — | TSA | TSA, Transcriptome Shotgun Assembly, ENV | — | メタトランスクリプトーム TSA |
| `TPA` | TPA | — | TPA, Third Party Data, TPA:assembly | — | Third Party Data |
| `TPA-WGS` | TPA-WGS | — | TPA, Third Party Data, TPA:assembly, WGS, STANDARD_DRAFT | — | TPA ドラフトゲノム |
| `TPA-GNM` | — | — | TPA, Third Party Data, TPA:assembly | — | TPA コンプリートゲノム |

**source_identifier** 列が空欄のカテゴリでは、ff_definition（DEFINITION 行）の生物名修飾子は `SOURCE_IDENTIFIER` キーで個別に指定してください。
`MAG` / `MAG-WGS` は `isolate` が自動的に使用されます（`SOURCE_IDENTIFIER` が指定されている場合はそちらが優先されます）。

**WGS の品質区分 KEYWORD** について: `STANDARD_DRAFT` はデフォルト値です。以下のうち1つを明示的に指定することもできます:

| KEYWORD | 説明 |
|---|---|
| `STANDARD_DRAFT` | 標準的なドラフトゲノム |
| `HIGH_QUALITY_DRAFT` | 高品質ドラフト |
| `IMPROVED_HIGH_QUALITY_DRAFT` | 改善された高品質ドラフト |
| `ANNOTATION_GRADE` | アノテーション向け品質 |
| `NON_CONTIGUOUS_FINISHED` | 未連結フィニッシュ |

**`MAG-WGS` の必須 source qualifier:**

| qualifier | 説明 |
|---|---|
| `isolate` | ゲノムの識別子（例: ゲノムビン名） |
| `metagenome_source` | 由来するメタゲノムの種類（例: `soil metagenome`） |
| `isolation_source` | サンプリング環境の説明 |
| `environmental_sample` | 自動付加（値なし） |

また `DBLINK` に `sequence read archive` が必要です。

---

## batch_replicon_builder の使い方

オルガネラ・プラスミド・ウイルス・ファージの配列を、アノテーションなし（source のみ）で、複数サンプルまとめて 1 組の `.ann` / `.fa` にします。完全長が基本で、nearly complete・partial も受け付けます。TSV の 1 行が配列 1 本です。分節ゲノムは分節ごとに 1 行書き、`source/segment` で区別します。1 サンプルが複数コンティグのドラフトは対象外です（batch_wgs_builder を使います）。

```bash
batch_replicon_builder examples/batch_replicon_builder/phage.tsv examples/batch_replicon_builder/phage.fasta \
  --common examples/batch_replicon_builder/common_example.json -o out
batch_replicon_builder examples/batch_replicon_builder/organelle.tsv examples/batch_replicon_builder/organelle.fasta \
  --common examples/batch_replicon_builder/common_example.json --category organelle -o out
```

| オプション | 内容 |
|---|---|
| `TSV` `FASTA` | サンプル TSV と multi-FASTA（TSV の `_entry` と FASTA の ID を過不足なく対応させる） |
| `--common`, `-m` | 共通 JSON（必須） |
| `--category` | `organelle` / `plasmid` / `virus` / `phage`。JSON の `_sequence_category` より優先 |
| `--out-dir`, `-o` | 出力先（既定 `.`） |
| `--prefix` | 出力ファイル名（既定は TSV のファイル名） |
| `--hold-date`, `-H` | 公開予定日 `YYYYMMDD`（`DATE/hold_date`） |

**共通 JSON**：`SUBMITTER`、`REFERENCE`、`DATE`、`COMMENT`（COMMON に 1 回）、`SOURCE`・`DBLINK`・`ST_COMMENT`（全エントリの既定値。同じ qualifier が TSV にあれば TSV を使う。例：採取地がすべて Japan なら `"SOURCE": {"geo_loc_name": "Japan"}`、BioProject が共通なら `"DBLINK": {"project": ["PRJDB..."]}`）、`SOURCE_IDENTIFIER`（既定は virus / phage が `isolate`、ほかは `strain`。`""` か `null` と書くと識別名なしで、ff_definition は `@@[organism]@@` だけ。`/isolate` などの qualifier 自体は source に出る）、`_sequence_category`、`ASSEMBLY_GAP`（任意。書いたときだけ N の並びに assembly_gap を付ける。形式は batch_wgs_builder と同じ）。1 回の登録は 1 種類です。

**TSV**：batch_wgs_builder と同じ 2 行見出し（1 行目 feature、2 行目 qualifier）。空のセルは共通 JSON の既定値を使い（既定値がなければ出力しない）、`-` のセルはそのエントリだけ既定値を出力しません（必須の source qualifier は空欄で出力）。

| 1 行目 | 2 行目 | 内容 |
|---|---|---|
| `_` | `_entry` | FASTA の ID（.ann のエントリ名）。必須 |
| `_` | `completeness` | `complete` / `nearly complete` / `partial`。必須 |
| `_` | `topology` | `circular` / `linear`（空なら linear。circular のときだけ TOPOLOGY を出す） |
| `DBLINK` | `project` / `biosample` / `sequence read archive` | 任意 |
| `ST_COMMENT` | 項目名 | 任意。`tagset_id` 以外に値があれば出力し、`tagset_id` は `Genome-Assembly-Data` を足す |
| `source` | qualifier 名 | `organism`・`geo_loc_name`・`collection_date`（必須。空なら空欄で出力）、`mol_type`（空なら genomic DNA）、`organelle`、`plasmid`、`segment` など |
| `COMMENT` | `line` | 任意。`;` で複数行。共通 JSON の COMMENT は COMMON に 1 回書かれ、TSV の COMMENT はそのエントリに追加の COMMENT として書かれる |

**ff_definition**（`P` は `@@[organism]@@ @@[<SOURCE_IDENTIFIER>]@@`。`SOURCE_IDENTIFIER` を空で書いたとき、その行に識別名がないとき、または organism に識別名が語として含まれるとき（例 `Lactobacillus phage pLHW1` / isolate `pLHW1`）は `@@[organism]@@` だけ。`M` は mol_type から DNA / RNA）

| 種類 | ff_definition |
|---|---|
| virus / phage | `P M, <completeness> genome` |
| virus / phage（segment あり） | `P M, segment @@[segment]@@, <completeness> sequence` |
| organelle | `P <mitochondrial、chloroplast など> M, <completeness> genome` |
| plasmid | `P plasmid @@[plasmid]@@ M, <completeness> sequence` |

**必須の source qualifier**：`organism`・`geo_loc_name`・`collection_date`。空のときは止まらず、値を空欄にして出力し、警告を出します（後から .ann を編集して埋める）。

**検査**（1 つでも当たれば何も書かずに止まります）：種類の値、organelle に `/organelle`・plasmid に `/plasmid` が必須、virus / phage に `/organelle` `/plasmid` は不可、`/segment` は virus / phage だけ、completeness と topology の値、partial かつ circular、`_entry` の重複、TSV と FASTA の ID の過不足、同じサンプル（biosample、識別名、organism。識別名なしのときは isolate）で segment の有無が混在・segment の重複。

例：[examples/batch_replicon_builder/](examples/batch_replicon_builder/)（phage、分節ウイルス、葉緑体とミトコンドリアの混在、1 株 2 プラスミド。配列は合成）

---

## ann_fix の使い方

gff2mss が出力した `.ann` に対して ddbj-validator が出した指摘（`validation_report.json` または `validation_report_details.txt`）を、
`.ann` 上で直接解消します。標準 GFF ができた後の修正は GFF に戻らず `.ann` を書き換える方針です。
操作は detect → apply の 2 段階で、apply は選んだコードにだけ適用されます。無変更の行は byte 単位でそのまま残ります。

```bash
# 1. validator を実行（非対話では -f 必須。--json でレポートを JSON にする）
ddbj-validator ddbj sub -o sub_out -f -j 1 --json

# 2. 指摘をコード別に一覧（既定操作つき）
ann_fix --ann sub/NAME.ann --report sub_out/reports/validation_report.json --detect [--json]

# 3. 既定操作をまとめて適用、または CODE=OP[:ARG] で個別指定
ann_fix --ann sub/NAME.ann --report sub_out/reports/validation_report.json --apply defaults --out sub/NAME.ann
ann_fix --ann sub/NAME.ann --report ... --apply 'ANN4300=misc,ANN5320=overlap-drop:other,AXS6810=artificial-location:low-quality sequence region' --out fixed.ann

# 4. 再検証（ann_fix は validator を呼びません）
```

| 操作 | 内容 |
|---|---|
| `misc` | CDS（と対になる mRNA）を `misc_feature` 1 本に格下げ。`locus_tag` は維持、`product`/`transl_table`/`codon_start` は除去し `note "nonfunctional CDS (...)"` を付ける |
| `artificial-location[:VALUE]` | CDS とその mRNA に `/artificial_location` を付ける（既定 `low-quality sequence region`） |
| `drop` | feature（と対になる mRNA/CDS）を削除 |
| `overlap-drop[:cds\|other]` / `overlap-misc[:cds\|other]` | 重なり系の指摘で片側を削除 / misc 化。`cds` は指摘された側（tRNA など）を落とし CDS を残す（既定）、`other` はメッセージ中の CDS 側を落とす |
| `collapse-repeats` | 行ごとにエントリ名や feature 名を書き直した形（表計算ソフトの出力など）を戻す。ファイル全体に 1 回だけ行う。見出しの行（`Entry Feature Location ...`）を消し、続く行の同じエントリ名を空け、1 回しか書けない feature（SUBMITTER、KEYWORD、DBLINK、DATE など）の続きの行の feature 名を空ける。続けて並んだ REFERENCE は、1 件が割れたもの（片方だけでは title・status・著者が揃わず、1 回しか書けない qualifier が重ならない）をまとめ、まったく同じものを 1 つにする。決められない組と、ほかのエントリをはさんで同じエントリ名がもう一度出るものは `review:` として表示し、変えない |

既定の対応: `ANN5320` → `overlap-drop:cds`、`ANN4300` → `misc`、`AXS6810` / `ANN6840` → `artificial-location`（CDS/mRNA のみ。intron など他の feature は skip）、`ANN0120` / `ANN0645` → `collapse-repeats`。
注意: validator の AXS6810（非標準スプライス部位）は qualifier によらず必ず報告されます（抑止条件が無い）。`artificial-location` は
登録者の判断を `.ann` に記録するためのもので、再検証しても AXS6810 の件数は減りません。
`ANN2520`（アイソフォームの locus_tag 共有）と `ANN2542`（`/gene` 無しの locus_tag 共有）は無視可として表示するだけです。
レポートはそれを出した `.ann` にしか適用できません。修正後のファイルに同じレポートを再適用すると「report does not match」で何も書かずに終了します（exit 1）。再検証してから新しいレポートで apply してください。同一実行内で先の操作が消した feature を指す指摘は skip として表示されます。
`--report` には validator の `--json` で出る `validation_report.json` を勧めます（テキストの `validation_report_details.txt` も読めます）。複数のファイルをまとめて検証したレポートでも、ann_fix は `--ann` のファイル名（`.ann` を除いたもの）の指摘だけを使います。検証したときと同じファイル名で渡してください。JSON にそのファイルの指摘が 1 つもなければ、レポートにあるファイル名を注意として表示します。テキストのレポートでそのファイルの節（`1. NAME`）がなければ、何も書かずに終了します（exit 1）。指摘を feature に当てるときは、行番号・feature 名・エントリ名と location（JSON ではその値、テキストではメッセージ中の `Found:`）を照合します。

`review:` に出た組など、人（またはエージェントが理由を添えて人に確かめたうえ）が決めることは、レポートなしで行を指定して実行します。行番号は `--ann` に渡したファイルの行で、`--apply` とは一緒に使えません。

```bash
ann_fix --ann NAME.ann --line 12=merge-previous --out NAME.ann   # 12 行目の feature を真上の同じ feature の続きにする
ann_fix --ann NAME.ann --line 12=drop --out NAME.ann             # 12 行目の feature を消す
```

短い配列を除くかどうかと、どの長さ未満を除くかは、登録者が決めます。長さは登録の種類で違い、ゲノム配列は 1,000 塩基（validator の ANN5045。WGS で真核生物・原核生物のときに出る）、ゲノム以外の一般的な登録は 200 塩基です。どちらも、理由があれば短い配列も認められます。`--min-length` で指定します（既定 1000）。判断の材料（本数、長さ、割合、除くと失われる feature、全コピーが短い配列にしかない tRNA）を出し、決まったら `.ann` と FASTA の両方から除きます。

```bash
ann_fix --ann NAME.ann --fasta NAME.fasta --short-seqs [--json] [--min-length 1000]
ann_fix --ann NAME.ann --fasta NAME.fasta --drop-short --out NAME.ann --fasta-out NAME.fasta
```

## ann_meta の使い方

持ち込んだ `.ann` のメタデータ（COMMON の DBLINK / SUBMITTER / REFERENCE / COMMENT / DATE / ST_COMMENT と、各エントリの `source` / `TOPOLOGY`）を
読み取り（`extract`）、編集した内容で書き戻します（`apply`）。それ以外の行（gene / CDS など）は byte 単位でそのまま残ります。

```bash
# 読み取り: stdout に JSON（--json は省略可）、--entries-out でエントリ表 TSV も書く
ann_meta extract --ann NAME.ann --fasta NAME.fasta --entries-out entries.tsv > meta.json

# 書き戻し: --out は --ann と同じでもよい（一時ファイルに書いて置き換え）
ann_meta apply --ann NAME.ann --common common.json --entries entries.tsv --out NAME.ann \
  --category GNM [--fasta NAME.fasta] [--allow-unknown q1,q2]
```

- `--common` は mss_builder の common JSON と同じ形に `SOURCE`（source の qualifier）、`SOURCE_IDENTIFIER`、
  `_extra`（COMMON の feature ごとの `[名前, 値]` の並び。`true` は値なし行、`false` は出力しない）を加えたもの:
  `{"DBLINK": {"project": "PRJDB1", "sample": "SAMD1"}, "SOURCE": {"organism": "Escherichia coli", "strain": "K-12"}, "_extra": {"COMMENT": [["line", "..."]]}}`
  形の検査は構造だけです（各項目は省略可、値は文字列・文字列のリスト・SOURCE では真偽値。`null` は「指定なし」として書きません）。
  必須項目（DBLINK の sample、SUBMITTER の著者、REFERENCE の status の値など）は検査しないので、一部だけ埋まった COMMON もそのまま保存できます。
  DBLINK の別名（`bioproject`、`biosample`、`sra`、`DRA`、`sequence read archive`）は MSS の名前で書きます（同じ項目を 2 つの名前で渡すと `bad_shape`）。
  `SOURCE_IDENTIFIER` は既知（または許可した）qualifier 名に限ります（`bad_source_identifier`）。
- `--common-only`: COMMON の SUBMITTER / REFERENCE / COMMENT / DATE の 4 種だけを書き戻します（DBLINK・ST_COMMENT・source・TOPOLOGY・エントリの行は触りません）。
  `ann_meta apply --common-only --ann NAME.ann --common common.json --out NAME.ann`。`--common` には 4 種と、その `_extra` だけを書けます
  （他のキーは終了 2、`not_allowed_with_common_only`）。`--entries` / `--category` / `--fasta` / `--allow-unknown` は付けられません（使い方の誤り、終了 1）。
- エントリ表 TSV（タブ区切り）: `#seq_id type seq_name status topology ff_definition` の後に qualifier 名の列。空欄は「指定なし」、flag は `yes`（例: `sequence1⇥chromosome⇥⇥complete⇥circular⇥⇥...`、⇥ はタブ）。
  同じ qualifier が 1 エントリに複数ある（`/note` 2 行など）ときは同じ名前の列を繰り返し、左から順に読み書きします。
  未知の qualifier の `yes` は flag（値なし行）として読みます。値が文字どおり `yes` の未知 qualifier とは区別できません（既知の非 flag qualifier の `yes` は値のまま）。
  `chromosome` / `plasmid` / `organelle` / `segment` / `submitter_seqid` / `ff_definition` の列は `reserved_qualifier`（役割は `type` / `seq_name` で指定）。
- `extract` の JSON の各エントリには、そのエントリ自身の DBLINK（`dblink`。MSS の名前 `project` / `sample` / `sequence_read_archive`、`sample` が 1 つなら文字列）と、
  値が COMMON の source から来た qualifier 名（`inherited`。名前順。ROLE・`submitter_seqid`・`ff_definition` は除く）が入ります。どちらも `apply` は読みません。
  畳めない DBLINK の行は `entry_dblink_extra`、1 エントリに DBLINK が 2 つあるときは `repeated_entry_dblink`（2 つ目は読まない）の note になります。
- `--fasta` があれば seq_id を FASTA と照合し長さに使います。無ければ既存 source の `1..N` から長さを取ります。
  `extract` は `--fasta` があればエントリを FASTA の順に並べ、`apply` は `.ann` に行の無いエントリを FASTA の順の位置（次のエントリの前）に差し込みます。
- `--allow-unknown` を省くと、入力 `.ann` に既にある未知の qualifier 名だけを許可します（そのままの往復はフラグ不要）。
- レイアウト: カテゴリが WGS / MAG-WGS / ENV / TSA / TSA-ENV で全エントリが unplaced かつエントリ別 qualifier が無いときは COMMON の source 1 つ
  （`1..E`、`submitter_seqid @@[entry]@@`。mss_builder の WGS・tsa2mss と同じ）、それ以外はエントリごとの source。
  COMMON の source に寄せると、source 行しか無いエントリ（feature の無い contig）は行が無くなり、エントリ名（1 列目）は残った最初の行に移ります。
  後でエントリごとの source に戻すと、そのエントリは FASTA の順の位置に戻ります。
- ff_definition: GNM / WGS / MAG / MAG-WGS / ENV / TSA / TSA-ENV では type・status から作り直し（上記 ff_definition の表と同じ規則）、
  NONE / GENE では表の `ff_definition` をそのまま書きます。そのままの往復でも作り直されるため、元の値と変わることがあります
  （例: GNM の単一 complete chromosome は `..., complete genome` → `..., chromosome, complete genome`）。
- 役割: `/chromosome` 等の無いエントリでも、ff_definition に `, chromosome` / `complete genome` があるか circular なら名前の無い chromosome として読みます。
  NONE / GENE（MISC やマーカーなど）では役割・名前・topology を与えたとおりに書き、役割の規則（unplaced は partial・linear など）は検査しません。
- `_extra` のキーは上記 6 つの COMMON feature に限り、名前は空にできません（`bad_shape`）。

終了コード: `0` 成功 / `1` 入力が読めない（stderr に 1 行） / `2` 入力の問題（stdout に
`{"issues": [{"field": ..., "entry": ..., "message": ...}]}`、出力は書かない。`forbidden_char`、`unknown_qualifier`、`reserved_qualifier`、
`bad_source_identifier`、`bad_shape: ...`、`bad_entries_tsv: ...`、`entry_missing_from_table: ...` など）。

## mss2ff の使い方

MSS アノテーションファイル（`.ann` または `.annt.tsv`）と FASTA ファイルから DDBJ Flat File を生成します。

### 基本的な使い方

```bash
# 基本
mss2ff annotation.ann genome.fa --division BCT --output output.ff

# 全オプション指定
mss2ff annotation.ann genome.fa \
    --output output.ff \
    --division BCT \
    --submission-date 2025-04-01 \
    --file-date 2025-04-01 \
    --email your@email.com \
    --accession AP000001
```

### オプション一覧

| オプション | 省略形 | デフォルト | 説明 |
|---|---|---|---|
| `ANN` | — | 必須 | MSS アノテーションファイル (.ann または .annt.tsv) |
| `FASTA` | — | なし | FASTA シーケンスファイル（CDS 翻訳に必要。source が COMMON に定義されている場合も必須） |
| `--output` | `-o` | 標準出力 | 出力ファイルパス |
| `--division` | `-d` | `UNK` | DDBJ division コード（BCT, VRL, PLN 等） |
| `--submission-date` | `-s` | 今日 | REFERENCE 1 の投稿日（YYYY-MM-DD） |
| `--file-date` | — | 今日 | LOCUS 行のファイル作成日（YYYY-MM-DD） |
| `--email` | — | `mss2ff@ddbj.nig.ac.jp` | NCBI Entrez API 用メールアドレス |
| `--accession` | `-a` | なし | 開始アクセッション番号 |
| `--no-taxonomy` | — | false | NCBI 分類情報の取得をスキップ |

#### アクセッション番号の形式

| 形式 | 例 |
|---|---|
| 2文字プレフィックス + 6桁以上 | `AP000001` |
| 4文字プレフィックス + 2桁バージョン + 6桁以上 | `AAXJ010000001` |
| 6文字プレフィックス + 2桁バージョン + 6桁以上 | `AAXJEM010000001` |

エントリーはアノテーションファイルの順に serial を +1 ずつ割り当てます。

---

<a id="english"></a>

---

# ddbj-submission-tools (English)

Python tools that help DDBJ submissions. They currently cover nucleotide sequence (nuc, MSS: Mass Submission System) submission files, plus a login tool for DDBJ accounts. Tools for BioProject, BioSample and other submissions will be added.

### Nucleotide sequences (nuc)

| Tool | Description |
|---|---|
| **egapx2mss** | Converts NCBI EGAPx output (ASN.1 format) to DDBJ MSS format (.ann / .fa) |
| **mss_builder** | Generates DDBJ MSS files (.ann / .fa) from a single FASTA file |
| **batch_wgs_builder** | Batch-generates DDBJ MSS WGS/MAG-WGS submission files for multiple genomes |
| **batch_replicon_builder** | Writes organelle, plasmid, virus or phage sequences of many samples into one pair of submission files |
| **mss2ff** | Generates DDBJ Flat Files from MSS annotation files |
| **tsa2mss** | Generates MSS files from transcriptome (TSA) FASTA |
| **ann_meta** | Reads and writes .ann metadata (COMMON, source, ...) as JSON |
| **gff2mss** | Generates MSS files from canonical INSDC GFF3 + FASTA |
| **ann_fix** | Resolves ddbj-validator findings in the .ann |
| **gff_from_tool** / **gff_normalize** / **gff_repair** / **gff_validate** / **gff_rename_ids** / **gff_check_accessions** / **gff_set_product** / **flatfile2gff** | GFF3 conversion, canonicalization, repair and validation ([GFF3 tools](#gff3-tools)) |

#### Scripts (python -m)

Single-purpose check, fix and lookup scripts. They are not installed as commands: run them with `python -m ddbj_submission_tools.nuc.<name>` (see `--help`). With the Claude Code plugin, use `ddbj-tools-python -m ddbj_submission_tools.nuc.<name>`.

| Name | Purpose |
|---|---|
| `check.assembly_gap` | Checks assembly_gap features against the runs of N in the FASTA, and suggests estimated_length (known / unknown) from the distribution of gap lengths |
| `check.mat_peptide` | Checks mat_peptide features against the CDS they belong to |
| `check.short_complete_cds` | Lists complete CDS shorter than a given amino-acid length |
| `check.strain` | Checks strain values that start with a culture collection code (pass NCBI's `coll_dump.txt` with `--coll-dump`) |
| `check.rrna` / `check.trna` | Extracts rRNA / tRNA sequences as FASTA and checks their names |
| `check.review` | Reviews an .ann and lists items to check |
| `check.ann_set` | Summarizes the .ann files of one submission |
| `fix.assembly_gap` | Adds assembly_gap features for runs of N that have none |
| `fix.edit` | Edits .ann files in batch with a JSON rule file |
| `fix.partial_ends` | Marks CDS ends without a start/stop codon (per transl_table, default 1) and mRNA ends that coincide with a CDS end as partial (`<` / `>`) |
| `fix.derivable_features` | Drops exon, intron, 5'UTR and 3'UTR features derivable from mRNA and CDS in a eukaryotic nuclear genome (not wrong to keep: ask the submitter first; viruses and organelles are skipped) |
| `fix.empty_qualifier` | Puts a temporary qualifier on feature lines that have none, or takes it out |
| `inspect.cds_seq` / `inspect.region` | Extracts CDS sequences (or translations) / the sequence of any location |
| `inspect.cds_locus_tag` | Lists the CDS of an entry with location and locus_tag |
| `inspect.source_location` / `inspect.source_organism` | Prints the location / organism of an entry's source |
| `inspect.submitter` | Prints SUBMITTER values (ab_name or email) of COMMON |

### Common

| Tool | Description |
|---|---|

---

## Table of Contents

- [Installation](#installation)
- [GFF3 tools](#gff3-tools)
- [gff2mss Usage](#gff2mss-usage)
  - [Config File (--mss-config)](#config-file---mss-config)
- [egapx2mss Usage](#egapx2mss-usage)
  - [Basic Usage](#basic-usage)
  - [Options](#options)
  - [Converting from .tbl / .fa directly](#converting-from-tbl--fa-directly)
  - [Common JSON File](#common-json-file)
  - [Sequence Role File (--sequence_roles)](#sequence-role-file---sequence_roles)
  - [Important Notes](#important-notes)
- [mss_builder Usage](#mss_builder-usage)
  - [Basic Usage](#basic-usage-1)
  - [Options](#options-1)
  - [WGS Mode and Chromosome Mode](#wgs-mode-and-chromosome-mode)
- [tsa2mss Usage](#tsa2mss-usage)
- [batch_wgs_builder Usage](#batch_wgs_builder-usage)
  - [Basic Usage](#basic-usage-2)
  - [Options](#options-2)
  - [TSV File Format](#tsv-file-format)
  - [Common JSON File](#common-json-file-1)
  - [Submission Categories (_submission_category)](#submission-categories-_submission_category)
- [batch_replicon_builder Usage](#batch_replicon_builder-usage)
- [mss2ff Usage](#mss2ff-usage)
  - [Basic Usage](#basic-usage-3)
  - [Options](#options-3)

---

## Installation

```bash
git clone https://github.com/ddbj/ddbj-submission-tools.git
cd ddbj-submission-tools
pip install -e .
```

Requires Python 3.11 or later. Using a container (`<version>` is the release tag without the `v`, e.g. `0.1.0`):

```bash
podman pull ghcr.io/ddbj/ddbj-submission-tools:<version>
podman run --rm -it -v $(pwd):/data ghcr.io/ddbj/ddbj-submission-tools:<version>
```

To build it locally: `podman build -t ddbj-submission-tools .`

## GFF3 tools

See `<command> --help` for the options of each tool.

| Command | Description |
|---|---|
| `gff_from_tool <tool> <input>` | Converts a gene predictor's GFF/GTF (augustus, braker, helixer, liftoff, maker, ...) to standard gene/mRNA/CDS GFF3. Run without arguments to list the supported tools |
| `gff_normalize` | Canonicalizes GFF3 to INSDC conventions |
| `gff_repair` | Repairs CDS issues such as internal stop codons |
| `gff_validate` | Checks GFF3 against INSDC / SO profiles |
| `gff_rename_ids --gff A.gff3 B.gff3 --out merged.gff3 --map map.tsv` | Merges GFF3 files and gives every feature an ID like `chr1_gene12-mRNA2-exon3`: genes numbered per seqid in coordinate order, lower levels per parent in transcription order. All CDS rows of one mRNA share one ID (`...-CDS1`). Only ID, Parent and Derives_from change. `--map` writes an old -> new ID table (TSV) |
| `gff_check_accessions A.gff3 ...` | Lists other databases' accessions (RefSeq, Ensembl, INSDC, UniProt, NCBI Gene LOC, ...) in ID, Name and Dbxref as TSV. Exit status 1 when any is found |
| `gff_set_product --gff in.gff3 --table products.tsv --out out.gff3` | Writes products from a 2-column TSV (ID, product) into a GFF3, on the CDS as in INSDC GFF. The ID may be a CDS, transcript or gene; every CDS below it gets the product (a tRNA, rRNA, ... without CDS takes it itself). A more specific ID wins. IDs not in the GFF and non-ASCII products are listed on stderr, exit status 1. Use it before `gff_rename_ids` |
| `flatfile2gff` | Converts a DDBJ flat file to GFF3 |

---

## gff2mss Usage

Creates DDBJ MSS `.ann` / `.fasta` files from a canonical GFF3 (gene → mRNA → CDS/exon) and its FASTA. See `gff2mss --help` for the options.

- Metadata (COMMON, source, assembly_gap, TOPOLOGY) is handled **exactly as in mss_builder**: pass the common JSON ([Common JSON File](#common-json-file)) and, when there are chromosomes or organelles, a sequence role file ([Sequence Role File](#sequence-role-file---sequence_roles)). Without a sequence role file, or when all sequences are `unplaced`, the submission is treated as WGS and one source goes in COMMON
- The `--mss-config` TOML holds only how annotation is converted
- Convert gene predictor output to canonical GFF3 first with `gff_from_tool` → `gff_normalize` ([GFF3 tools](#gff3-tools))

### Basic Usage

```bash
# Example (examples/gff2mss/)
gff2mss --gff examples/gff2mss/citrus.gff3 --fasta examples/gff2mss/citrus.fasta \
        --mss-config examples/gff2mss/mss.toml --common examples/gff2mss/common.json \
        --out out/citrus
# -> out/citrus.ann and out/citrus.fasta

# With chromosomes / organelles
gff2mss ... --sequence_roles sequence_roles.tsv --out out/genome
```

### Config File (--mss-config)

| Section | Key | Default | Meaning |
|---|---|---|---|
| `[locus_tag]` | `prefix` | (required) | locus_tag prefix (registered with the BioProject). A `locus_tag` in the GFF is used as is |
| | `width` / `start` / `step` | `6` / `10` / `10` | number of digits, first number, increment (`CIT_000010`, `CIT_000020`, ...) |
| `[cds]` | `transl_table` | `1` | genetic code |
| `[product]` | `default` | `hypothetical protein` | value when the GFF has no product |
| | `map` | none | 2-column TSV (CDS, mRNA or gene ID, product); takes precedence over the GFF. A GFF product is taken from the CDS, then the mRNA (`gff_set_product` can write it into the GFF) |
| `[transcript]` | `mode` | `nonredundant` | `minimal`: first transcript per gene only / `nonredundant`: every mRNA, identical CDSs once / `full`: a CDS for every mRNA |
| | `emit_mrna` | `true` | `false` writes CDS only, no mRNA (prokaryotes, organelles) |
| | `emit_intron` | `false` | `true` writes the GFF introns (with the gene's locus_tag). Introns are implied by the mRNA/CDS join, so they are not needed without a specific reason. Exons are never written |

`[source]` and `[assembly_gap]` are not used (a warning is printed if present); put them in the common JSON `SOURCE` and `ASSEMBLY_GAP`.

### Warnings (`[gff2mss] WARNING ...` / `ERROR ...`)

The example above prints this warning:

```
[gff2mss] WARNING root-ignored: BDQV01000200.1: ignored 1 root feature(s) of type(s) ['region']; only gene/RNA roots are converted
```

| Code | Meaning | Action |
|---|---|---|
| `root-ignored` (type `region`) | The whole-sequence `region` is not converted; the source comes from the common JSON | None |
| `root-ignored` (other types) | Features whose root is not a gene or RNA are not converted and are missing from the `.ann` | Fix the GFF with `gff_normalize`, or confirm the features are not needed |
| `missing-sequence` (ERROR) | A GFF seqid is not in the FASTA; its features are missing | Make the sequence names in the GFF and FASTA match |
| `moved-to-common` | The TOML has `[source]` or `[assembly_gap]` | Move it to the common JSON `SOURCE` / `ASSEMBLY_GAP` |
| `unknown-config-key` | The TOML has an unknown section | Check the spelling |

If the common JSON or sequence role file cannot be read, gff2mss exits with `Error: failed to load ...` (as mss_builder does).

---

## egapx2mss Usage

Converts ASN.1 files produced by NCBI EGAPx into DDBJ MSS format `.ann` / `.fa` files.

### Basic Usage

```bash
# Basic conversion (output: input.ann / input.fa)
egapx2mss input.asn --common examples/egapx2mss/common_example.json

# Specify output directory and filename
egapx2mss input.asn \
  --common examples/egapx2mss/common_example.json \
  --outdir results/ \
  --prefix output
```

By default, output files are written to the same directory as the input file, using the input basename as the prefix.
The second example above produces `results/output.ann` and `results/output.fa`.

### Options

| Option | Description |
|---|---|
| `input` | Input ASN.1 file (.asn). Can be omitted when both `--tbl` and `--fsa` are provided. |
| `-o`, `--outdir` | Output directory (created if absent; default: same directory as input file) |
| `-p`, `--prefix` | Output filename prefix, basename only — no directory separators (default: input basename) |
| `--common` | Common metadata JSON file (DBLINK, SUBMITTER, REFERENCE, etc.) |
| `--submission_category` | Submission category (`WGS`, `GNM`, `MAG-WGS`, etc.). Overrides `_submission_category` in the JSON (see below). |
| `--sequence_roles` | Sequence role file (TSV; see below). The legacy name `--chromosomes` is still accepted. |
| `--bin-dir` | Directory for asn2gb / asn2fsa binaries (default: `bin/` at the repository root; `/app/bin` in the container) |
| `--add_gene` | Also output gene features (DDBJ does not use them, so they are omitted by default; locus_tag and gene stay on child features such as mRNA and CDS) |
| `--locus-tag-prefix PREFIX` | Replace the locus_tag prefix given to EGAPx (e.g. `egapxtmp_000010` → `PREFIX_000010`); 3-12 alphanumeric characters starting with a letter |
| `--keep-tmp` | Keep intermediate files (.tbl, raw FASTA) |
| `--tbl` | Pre-existing NCBI feature table (.tbl); skips step 1/3 |
| `--fsa` | Pre-existing FASTA file (.fa/.fsa); skips step 2/3 |
| `--preconvert-only` | Run steps 1/3 and 2/3 only (generate .tbl and .fa, then stop) |

### Converting from .tbl / .fa directly

When both `--tbl` and `--fsa` are provided, the ASN.1 input file can be omitted.
Only step 3/3 (MSS annotation conversion) is executed, and `asn2gb` / `asn2fsa` are not needed.

```bash
# Run step 3/3 only using existing .tbl and .fa files
egapx2mss --tbl input.tbl --fsa input.fa \
  --common common_example.json \
  --outdir results/ --prefix output
```

You can also run only steps 1/3 and 2/3 using `--preconvert-only`:

```bash
# Generate .tbl and .fa without MSS conversion
egapx2mss input.asn --preconvert-only --outdir tmp/
```

When re-running on the same input, any step whose output file already exists is automatically skipped.

### Common JSON File

The JSON file specified with `--common` describes submitter information, references, and BioProject/BioSample links.
`DBLINK.project` and `DBLINK.sample` are required.

```json
{
    "DBLINK": {
        "project": "PRJD000001",
        "sample": "SAMD000001",
        "DRA": ["DRA000001"]
    },
    "SUBMITTER": {
        "ab_name": ["Mishima,T."],
        "contact": "Taro Mishima",
        "email": "xxx@ddbj.nig.ac.jp",
        "institute": "National Institute of Genetics",
        "country": "Japan"
    },
    "REFERENCE": [{
        "title": "Genome sequencing of ...",
        "ab_name": ["Mishima,T."],
        "status": "Unpublished",
        "year": 2025
    }],
    "SOURCE": {
        "organism": "Brassica rapa",
        "mol_type": "genomic DNA",
        "cultivar": "NAPPA"
    },
    "SOURCE_IDENTIFIER": "cultivar",
    "ASSEMBLY_GAP": [
        {
            "enabled": true,
            "linkage_evidence": "proximity ligation",
            "min_gap_length": 100,
            "max_gap_length": 100,
            "gap_type": "within scaffold",
            "estimated_length": "unknown"
        },
        {
            "enabled": true,
            "linkage_evidence": "paired-ends",
            "min_gap_length": 10,
            "gap_type": "within scaffold",
            "estimated_length": "known"
        }
    ]
}
```

- Trailing commas (JSON5-style) are accepted.
- Sample file: [examples/egapx2mss/common_example.json](examples/egapx2mss/common_example.json)

#### _submission_category

Setting the `_submission_category` key automatically injects the appropriate DATATYPE, DIVISION, and KEYWORD values, and warns when required source qualifiers or DBLINK fields are missing.

```json
{
    "_submission_category": "GNM",
    ...
}
```

The `--submission_category` command-line option overrides the JSON value.
See [Submission Categories](#submission-categories-_submission_category) for a full list of supported categories.

#### DATE (release date)

To hold the entries until a date, set `hold_date` in `DATE` as `YYYYMMDD`. Without it, the entries are released as soon as the submission is processed.

```json
{
    "DATE": {"hold_date": "20271231"}
}
```

#### SOURCE Section

Qualifiers listed under `SOURCE` are written directly into the source feature.

`SOURCE_IDENTIFIER` specifies which qualifier in `SOURCE` is used as the **intraspecific identifier** for the organism.
It is reflected in the DEFINITION line of the published flat file — for example, `"SOURCE_IDENTIFIER": "cultivar"` produces a definition like
`Brassica rapa NAPPA DNA, chromosome 1, complete sequence.`
The legacy key `INFRASPECIFIC_NAME_MODIFIER` is still accepted for backward compatibility.

#### ASSEMBLY_GAP Section

Runs of consecutive N bases are automatically detected and written as `assembly_gap` features in the annotation file.
`ASSEMBLY_GAP` is specified as an **array**, allowing multiple rules with different length ranges to be applied in priority order.
For each N-run, rules are evaluated from the first entry; the first matching rule is applied.
Output rows are in ascending coordinate order.

Fields for each rule:

| Field | Required | Default | Description |
|---|---|---|---|
| `enabled` | — | `true` | Set to `false` to skip this rule |
| `linkage_evidence` | ✓ | — | Evidence for how the gap was introduced (see table below) |
| `min_gap_length` | — | `10` | Minimum gap length to annotate |
| `max_gap_length` | — | no limit | Maximum gap length to annotate |
| `gap_type` | — | recommended | Value for the `gap_type` qualifier |
| `estimated_length` | — | recommended | Value for the `estimated_length` qualifier (`known` or `unknown`) |

If `gap_type` and `estimated_length` are omitted, recommended values are applied based on `linkage_evidence`:

| linkage_evidence | gap_type | estimated_length |
|---|---|---|
| `paired-ends` | within scaffold | known |
| `proximity ligation` | within scaffold | unknown |
| `align genus` | within scaffold | unknown |

Valid values for `linkage_evidence`:

| Value | When to use |
|---|---|
| `paired-ends` | Scaffolding with paired-end reads |
| `proximity ligation` | Scaffolding with Hi-C |
| `align genus` | Determined by alignment to a congeneric genome |
| `align xgenus` | Determined by alignment to a genome from another genus |
| `align trnscpt` | Determined by transcript alignment |
| `map` | Determined from a genetic or physical map |
| `within clone` | Determined from within-clone sequence |
| `clone contig` | Determined from a clone contig |
| `strobe` | Scaffolding with strobe reads |
| `unspecified` | Other / unknown |

**Example (Hi-C scaffolding + paired-ends, two rules):**

```json
"ASSEMBLY_GAP": [
    {
        "enabled": true,
        "linkage_evidence": "proximity ligation",
        "min_gap_length": 100,
        "max_gap_length": 100,
        "gap_type": "within scaffold",
        "estimated_length": "unknown"
    },
    {
        "enabled": true,
        "linkage_evidence": "paired-ends",
        "min_gap_length": 10,
        "gap_type": "within scaffold",
        "estimated_length": "known"
    }
]
```

In this example, N-runs of exactly 100 bases are annotated with the first rule (`unknown`),
while N-runs of 10–99 bases are annotated with the second rule (`known`).
N-runs shorter than 10 bases match no rule and are not annotated.

### Sequence Role File (--sequence_roles)

A 5-column tab-separated file (conventionally `sequence_roles.tsv`) that classifies sequences into chromosomes, organelles, plasmids, segments, or unplaced scaffolds.
Formerly called the *chromosome table* and passed via `--chromosomes`; the legacy option name is still accepted for backward compatibility.

```
# seq_id    type          seq_name       status    topology
Chr1        chromosome    1              complete  linear
ChrM        organelle     mitochondrion  complete  circular
scaffold001 unplaced                     partial   linear
```

| Column | Description |
|---|---|
| seq_id | Sequence ID from the FASTA header |
| type | `chromosome` / `organelle` / `plasmid` / `segment` / `unplaced` |
| seq_name | Chromosome number or organelle name. Required for `plasmid`, and for `chromosome` / `segment` when there are 2 or more entries of that type across the submission (an empty value raises an error). May be empty for a single chromosome, a single segment, or unplaced |
| status | `complete` / `partial` |
| topology | `linear` / `circular` |

- If omitted, all sequences are treated as unplaced and output in WGS mode.
- Lines beginning with `#` are treated as comments.
- The source feature's ff_definition (the DEFINITION line) is emitted as a DDBJ MSS meta-notation template (`@@[qualifier_name]@@`), which is expanded to the actual qualifier value on the same source feature at registration time.
- `segment` (a segment of a segmented/multipartite genome) is output as `complete genome` / `partial genome` (no `/segment` qualifier on source) when there is only one `segment` entry across the whole submission, or as `segment @@[segment]@@, complete sequence` / `segment @@[segment]@@, unlocalized sequence @@[entry]@@` (with `/segment` on source) when there are multiple.
- The full ff_definition decision table by type / count / status is below. `{P}` = `@@[organism]@@ @@[{source_identifier}]@@` (`source_identifier` = the name of the `SOURCE_IDENTIFIER` qualifier; `@@[organism]@@` alone when empty/None); `{mol}` is the mol_type-derived token (DNA / RNA / tRNA / rRNA / mRNA):

| type | count | status | ff_definition |
|------|-------|--------|---------------|
| unplaced (entry=None) | — | is_wgs=true | `{P} {mol}, @@[submitter_seqid]@@` |
| unplaced (entry=None) | — | is_wgs=false | `{P} {mol}, unplaced sequence @@[entry]@@` |
| chromosome | count==1 | complete | `{P} {mol}, chromosome, complete genome` |
| chromosome | count≥2 | complete | `{P} {mol}, chromosome @@[chromosome]@@, complete sequence` |
| chromosome | count==1 | partial | `{P} {mol}, chromosome, partial genome` |
| chromosome | count≥2 | partial | `{P} {mol}, chromosome @@[chromosome]@@, unlocalized sequence @@[entry]@@` |
| organelle | — | complete | `{P} {organelle_code} {mol}, complete genome` |
| organelle | — | partial | `{P} {organelle_code} {mol}, partial genome` |
| plasmid | — | complete | `{P} plasmid @@[plasmid]@@ {mol}, complete sequence` |
| plasmid | — | partial | `{P} plasmid @@[plasmid]@@ {mol}, partial sequence` |
| segment | count==1 | complete | `{P} {mol}, complete genome` |
| segment | count==1 | partial | `{P} {mol}, partial genome` |
| segment | count≥2 | complete | `{P} {mol}, segment @@[segment]@@, complete sequence` |
| segment | count≥2 | partial | `{P} {mol}, segment @@[segment]@@, unlocalized sequence @@[entry]@@` |
| other (unknown type) | — | — | `{P} {mol}, @@[entry]@@` |

  - The branches that emit `@@[chromosome]@@` / `@@[plasmid]@@` / `@@[segment]@@` (chromosome count≥2 / plasmid / segment count≥2) require a non-empty `seq_name`; an empty one raises `ValueError`.
  - `{organelle_code}` is the `/organelle` value converted to its DEFINITION adjectival form (`mitochondrion`→`mitochondrial`, `plastid:chloroplast`→`chloroplast`, etc.); it is not meta-notation.

### Important Notes

#### Automatic Download of asn2gb / asn2fsa

`egapx2mss` uses NCBI's `asn2gb` and `asn2fsa` commands internally.
These binaries are automatically downloaded from the NCBI FTP server on first run
and cached in the directory specified by `--bin-dir` (default: `bin/`).

- macOS: `asn2gb.mac`, `asn2fsa.mac`
- Linux: `asn2gb.linux64`, `asn2fsa.linux64`

#### Binary Expiration

NCBI's `asn2gb` / `asn2fsa` binaries have an **expiration date**.
An expired binary returns empty output.
`egapx2mss` detects this and automatically re-downloads the latest version and retries once.
If the retry also fails, verify that the input file is a valid ASN.1 file.

#### Catenated ASN.1 Files

ASN.1 files output by EGAPx contain multiple concatenated `Seq-entry ::=` blocks.
While `asn2gb` supports this format natively, `asn2fsa` does not.
`egapx2mss` handles this by splitting the blocks into temporary files internally.

---

## mss_builder Usage

Generates DDBJ MSS format `.ann` / `.fa` files from a FASTA file.
Use this for WGS contig submissions without gene annotations, or for complete genome submissions with chromosome/organelle assignments.

### Basic Usage

```bash
# WGS submission (all sequences treated as unplaced contigs)
mss_builder genome.fa --common examples/mss_builder/common_example.json

# Specify output directory and filename
mss_builder genome.fa \
  --common examples/mss_builder/common_example.json \
  --outdir results/ --prefix output

# Complete genome submission (with a sequence role file)
mss_builder genome.fa \
  --common examples/mss_builder/common_example.json \
  --sequence_roles sequence_roles.tsv \
  --outdir results/ --prefix output
```

### Options

| Option | Description |
|---|---|
| `input` | Input FASTA file (.fa / .fasta) |
| `-o`, `--outdir` | Output directory (created if absent; default: same directory as input file) |
| `-p`, `--prefix` | Output filename prefix, basename only — no directory separators (default: input basename) |
| `--common` | Common metadata JSON file (same format as egapx2mss) |
| `--submission_category` | Submission category (`WGS`, `GNM`, `MAG-WGS`, etc.). Overrides `_submission_category` in the JSON (see below). |
| `--sequence_roles` | Sequence role file TSV (if omitted, WGS mode is used). The legacy name `--chromosomes` is still accepted. |

The common JSON format is the [same as egapx2mss](#common-json-file).
`DBLINK.project` and `DBLINK.sample` are required.

### WGS Mode and Chromosome Mode

**WGS mode** (no `--sequence_roles`; the legacy `--chromosomes` option is equivalent):

- The source feature is written in the COMMON block using `@@[entry]@@` meta-notation.
- Each entry contains only `assembly_gap` features (if `ASSEMBLY_GAP` is configured).

**Chromosome mode** (`--sequence_roles` specified; the legacy `--chromosomes` option is equivalent):

- A separate source feature is written per entry.
- Chromosome/organelle names, topology, and completeness are derived from the sequence role file.

---

## tsa2mss Usage

Creates DDBJ MSS TSA (Transcriptome Shotgun Assembly) submission files (`.ann` / `.fa`) from a transcript assembly FASTA and a common JSON.
Only TSA citing a READ ARCHIVE (DRA/SRA runs in DBLINK) is supported; EST-based TSA with PRIMARY lines is not.
`--meta` handles metatranscriptome assemblies.

```bash
tsa2mss transcripts.fa --common examples/tsa2mss/common_tsa.json -o out/ -p tsa
tsa2mss transcripts.fa --common examples/tsa2mss/common_meta_tsa.json --meta -o out/ -p meta_tsa
```

| Option | Description |
|---|---|
| `input` | Input FASTA (sequences oriented 5'→3' in the transcription direction) |
| `-o/--outdir`, `-p/--prefix` | Output directory / basename (same as mss_builder) |
| `--common JSON` | Required. DBLINK, SUBMITTER, REFERENCE, ST_COMMENT, SOURCE, ASSEMBLY_GAP, … |
| `--meta` | Metatranscriptome: adds KEYWORD `ENV` and `/environmental_sample` (DIVISION stays TSA) |

Output:

- `DIVISION` `TSA`; `KEYWORD` `TSA`, `Transcriptome Shotgun Assembly` (plus `ENV` with `--meta`)
- One source in COMMON (`1..E`, `submitter_seqid` = `@@[entry]@@`); `mol_type` defaults to `transcribed RNA`
- Required (warned and written empty if missing): DBLINK `sequence read archive`; SOURCE `geo_loc_name`, `collection_date` (and `isolation_source` with `--meta`); ST_COMMENT (tagset_id `Assembly-Data`) `Assembly Method`, `Sequencing Technology` (`Coverage` and `Assembly Name` are optional; write the version right after ` v. ` in `Assembly Method`, separate multiple sequencers with `; `)
- Recommended: SOURCE `tissue_type`, `dev_stage`, `sex` or `mating_type` (omit for assemblies pooled from different conditions)
- Runs of 6 or more N must be marked: set `ASSEMBLY_GAP` (e.g. `linkage_evidence: paired-ends`, `min_gap_length: 6`). TSA cannot use `estimated_length` `unknown`, so settings that resolve to it (e.g. `align genus`) exit with an error

---

## batch_wgs_builder Usage

Batch-generates DDBJ MSS WGS/MAG-WGS submission files (`.ann` / `.fa`) for multiple genomes from a sample list TSV and a common JSON file.

### Basic Usage

```bash
# WGS batch generation
batch_wgs_builder sample_list_WGS.tsv \
  --common examples/batch_wgs_builder/common_example.json \
  --out-dir output_dir
```

Output files are named `{biosample}_{value}.ann` / `.fa`, where the value is that of the qualifier named by `SOURCE_IDENTIFIER` in the common JSON (`strain`, `cultivar`, ...). Without `SOURCE_IDENTIFIER`, `strain` (or else `isolate`) is used; a sample with no value gets `NO_IDENTIFIER`.

### Options

| Option | Short | Description |
|---|---|---|
| `tsv` | — | Sample list TSV (required) |
| `--common` | `-m` | Common metadata JSON file |
| `--out-dir` | `-o` | Output directory (default: `.`) |
| `--hold-date` | `-H` | Public release hold date (YYYYMMDD) |
| `--submission_category` | — | Submission category (`WGS`, `MAG-WGS`, etc.). Overrides `_submission_category` in the JSON and in every TSV row. |

### TSV File Format

The TSV has two header rows: row 1 contains feature names, row 2 contains qualifier names.

```
_           DBLINK    DBLINK      DBLINK                  ST_COMMENT        ...  source    source  ...  COMMENT
_file_path  project   biosample   sequence read archive   Assembly Method   ...  organism  strain  ...  line
path/to/genome.fa.gz  PRJDB99999  SAMD999997  DRR999997  Skesa v. 1.0      ...  Homo sapiens  HG001  ...  Comment text
```

| Header (row 1 / row 2) | Description |
|---|---|
| `_` / `_file_path` | Path to the FASTA file (required) |
| `_` / `_submission_category` | Submission category (`WGS`, `MAG-WGS`, etc.; default is `WGS` if omitted; see below) |
| `DBLINK` / `project` | BioProject ID |
| `DBLINK` / `biosample` | BioSample ID |
| `DBLINK` / `sequence read archive` | DRA accession(s) (semicolon-separated for multiple) |
| `ST_COMMENT` / `Assembly Method` etc. | Genome-Assembly-Data qualifiers |
| `source` / `organism` etc. | source feature qualifiers |
| `COMMENT` / `line` | COMMENT block content (semicolon-separated for multiple lines) |

Sample file: [examples/batch_wgs_builder/sample_list_WGS.tsv](examples/batch_wgs_builder/sample_list_WGS.tsv)

### Common JSON File

Describes metadata common to all samples: SUBMITTER, REFERENCE, ASSEMBLY_GAP, SOURCE_IDENTIFIER, etc.
**DBLINK is not required** here (it is specified per sample in the TSV), but common DBLINK or SOURCE values may be included and will be overridden by TSV values.

```json
{
    "SUBMITTER": {
        "ab_name": ["Suzuki,K.", "Doe,J."],
        "contact": "Jane Doe",
        "email": "xxx@ddbj.nig.ac.jp",
        "institute": "National Institute of Genetics",
        "country": "Japan",
        "city": "Mishima",
        "street": "Yata 1111",
        "zip": "411-8540"
    },
    "REFERENCE": [{
        "ab_name": ["Suzuki,K.", "Doe,J."],
        "status": "Unpublished",
        "title": "Genome sequences for ..."
    }],
    "SOURCE_IDENTIFIER": "strain",
    "ASSEMBLY_GAP": [
        {
            "enabled": true,
            "linkage_evidence": "paired-ends",
            "min_gap_length": 10,
            "gap_type": "within scaffold",
            "estimated_length": "known"
        }
    ]
}
```

For details on `ASSEMBLY_GAP`, see the [ASSEMBLY_GAP Section](#assembly_gap-section) in the egapx2mss documentation.

Sample file: [examples/batch_wgs_builder/common_example.json](examples/batch_wgs_builder/common_example.json)

### Submission Categories (_submission_category)

The submission category can be specified in three ways (in decreasing priority):

1. **CLI option** `--submission_category CATEGORY` — overrides the TSV and JSON for all samples
2. **TSV** `_submission_category` column — set per row (`batch_wgs_builder` only)
3. **Common JSON** `_submission_category` key — default applied to all samples

When a category is set, DATATYPE / DIVISION / KEYWORD are injected automatically.
Missing required fields trigger a warning and are filled with empty values.

| Category | DATATYPE | DIVISION | Main KEYWORD | source_identifier | Typical use |
|---|---|---|---|---|---|
| (none) | — | — | — | — | No category |
| `GNM` | — | — | — | — | Complete genome |
| `WGS` | WGS | — | WGS, STANDARD_DRAFT | — | Draft genome (WGS) |
| `ENV` | — | ENV | ENV | — | Environmental DNA |
| `MAG` | — | ENV | ENV, MAG, Metagenome Assembled Genome | `isolate` | MAG (complete genome) |
| `MAG-WGS` | WGS | ENV | ENV, MAG, Metagenome Assembled Genome, WGS, STANDARD_DRAFT | `isolate` | MAG (draft genome) |
| `TSA` | — | TSA | TSA, Transcriptome Shotgun Assembly | — | Transcriptome Shotgun Assembly |
| `TSA-ENV` | — | TSA | TSA, Transcriptome Shotgun Assembly, ENV | — | Metatranscriptome TSA |
| `TPA` | TPA | — | TPA, Third Party Data, TPA:assembly | — | Third Party Data |
| `TPA-WGS` | TPA-WGS | — | TPA, Third Party Data, TPA:assembly, WGS, STANDARD_DRAFT | — | TPA draft genome |
| `TPA-GNM` | — | — | TPA, Third Party Data, TPA:assembly | — | TPA complete genome |

The **source_identifier** column indicates the qualifier automatically used as the intraspecific modifier in the DEFINITION line.
For `MAG` / `MAG-WGS`, `isolate` is used by default; an explicit `SOURCE_IDENTIFIER` in the JSON takes precedence.

**WGS draft quality keywords:** `STANDARD_DRAFT` is the default. One of the following may be specified explicitly:

| KEYWORD | Description |
|---|---|
| `STANDARD_DRAFT` | Standard draft |
| `HIGH_QUALITY_DRAFT` | High-quality draft |
| `IMPROVED_HIGH_QUALITY_DRAFT` | Improved high-quality draft |
| `ANNOTATION_GRADE` | Annotation-grade quality |
| `NON_CONTIGUOUS_FINISHED` | Non-contiguous finished |

**Required source qualifiers for `MAG-WGS`:**

| Qualifier | Description |
|---|---|
| `isolate` | Genome identifier (e.g. bin name) |
| `metagenome_source` | Type of source metagenome (e.g. `soil metagenome`) |
| `isolation_source` | Description of the sampling environment |
| `environmental_sample` | Added automatically (no value) |

`DBLINK` must also include a `sequence read archive` entry.

---

## batch_replicon_builder Usage

Writes organelle, plasmid, virus or phage sequences of many samples, without annotation (source only), into one `.ann` / `.fa` pair. Complete sequences are the main use; nearly complete and partial are accepted. One TSV row is one sequence; a segmented genome is one row per segment, told apart by `source/segment`. Draft genomes of several contigs per sample are out of scope (use batch_wgs_builder).

```bash
batch_replicon_builder examples/batch_replicon_builder/phage.tsv examples/batch_replicon_builder/phage.fasta \
  --common examples/batch_replicon_builder/common_example.json -o out
batch_replicon_builder examples/batch_replicon_builder/organelle.tsv examples/batch_replicon_builder/organelle.fasta \
  --common examples/batch_replicon_builder/common_example.json --category organelle -o out
```

| Option | Description |
|---|---|
| `TSV` `FASTA` | Sample TSV and multi-FASTA (every `_entry` in the TSV matches one FASTA ID, and vice versa) |
| `--common`, `-m` | Common JSON (required) |
| `--category` | `organelle` / `plasmid` / `virus` / `phage`; overrides `_sequence_category` in the JSON |
| `--out-dir`, `-o` | Output directory (default `.`) |
| `--prefix` | Output file name (default: the TSV file name) |
| `--hold-date`, `-H` | Hold date `YYYYMMDD` (`DATE/hold_date`) |

**Common JSON**: `SUBMITTER`, `REFERENCE`, `DATE`, `COMMENT` (once in COMMON); `SOURCE`, `DBLINK`, `ST_COMMENT` (defaults for every entry; a TSV value for the same qualifier wins; e.g. `"SOURCE": {"geo_loc_name": "Japan"}` when every sample comes from Japan, `"DBLINK": {"project": ["PRJDB..."]}` for a shared BioProject); `SOURCE_IDENTIFIER` (default `isolate` for virus / phage, `strain` otherwise; written as `""` or `null` it means no identifier: ff_definition has `@@[organism]@@` only, while `/isolate` and the like are still written in source), `_sequence_category`, `ASSEMBLY_GAP` (optional; only then N runs get assembly_gap features; same format as batch_wgs_builder). One submission is one category.

**TSV**: the 2-row header of batch_wgs_builder (row 1 feature, row 2 qualifier). An empty cell takes the common JSON default (nothing is written when there is none); a cell of `-` drops the default for that entry (a required source qualifier is then written empty).

| Row 1 | Row 2 | Meaning |
|---|---|---|
| `_` | `_entry` | FASTA ID (entry name in the .ann); required |
| `_` | `completeness` | `complete` / `nearly complete` / `partial`; required |
| `_` | `topology` | `circular` / `linear` (empty = linear; TOPOLOGY is written only for circular) |
| `DBLINK` | `project` / `biosample` / `sequence read archive` | optional |
| `ST_COMMENT` | item name | optional; written only when an item other than `tagset_id` has a value, with `tagset_id` `Genome-Assembly-Data` added |
| `source` | qualifier name | `organism`, `geo_loc_name`, `collection_date` (required; written empty when missing), `mol_type` (genomic DNA when empty), `organelle`, `plasmid`, `segment`, ... |
| `COMMENT` | `line` | optional; `;` separates lines. The common JSON's COMMENT is written once in COMMON; a TSV COMMENT is an extra COMMENT for that entry |

**ff_definition** (`P` is `@@[organism]@@ @@[<SOURCE_IDENTIFIER>]@@`, or `@@[organism]@@` alone when `SOURCE_IDENTIFIER` is written empty, the row has no identifier value or the organism name contains it as whole words, e.g. `Lactobacillus phage pLHW1` / isolate `pLHW1`; `M` is DNA or RNA from mol_type)

| Category | ff_definition |
|---|---|
| virus / phage | `P M, <completeness> genome` |
| virus / phage (with segment) | `P M, segment @@[segment]@@, <completeness> sequence` |
| organelle | `P <mitochondrial, chloroplast, ...> M, <completeness> genome` |
| plasmid | `P plasmid @@[plasmid]@@ M, <completeness> sequence` |

**Required source qualifiers**: `organism`, `geo_loc_name`, `collection_date`. When one is empty the run does not stop: it is written with an empty value and a warning is printed (fill it in the .ann later).

**Checks** (any hit stops the run before anything is written): the category value; `/organelle` required for organelle and `/plasmid` for plasmid; no `/organelle` or `/plasmid` for virus / phage; `/segment` only for virus / phage; completeness and topology values; partial and circular together; duplicate `_entry`; IDs missing from the TSV or the FASTA; within one sample (biosample, identifier and organism; isolate when there is no identifier), rows with and without segment, or a repeated segment.

Examples: [examples/batch_replicon_builder/](examples/batch_replicon_builder/) (phage, a segmented virus, mitochondria and chloroplasts together, two plasmids of one strain; synthetic sequences)

---

## mss2ff Usage

Generates a DDBJ Flat File from an MSS annotation file (`.ann` or `.annt.tsv`) and a FASTA file.

### Basic Usage

```bash
# Basic
mss2ff annotation.ann genome.fa --division BCT --output output.ff

# All options
mss2ff annotation.ann genome.fa \
    --output output.ff \
    --division BCT \
    --submission-date 2025-04-01 \
    --file-date 2025-04-01 \
    --email your@email.com \
    --accession AP000001
```

### Options

| Option | Short | Default | Description |
|---|---|---|---|
| `ANN` | — | required | MSS annotation file (.ann or .annt.tsv) |
| `FASTA` | — | none | FASTA sequence file (required for CDS translation; also required when source is defined only in COMMON) |
| `--output` | `-o` | stdout | Output file path |
| `--division` | `-d` | `UNK` | DDBJ division code (BCT, VRL, PLN, etc.) |
| `--submission-date` | `-s` | today | Submission date for Reference 1 (YYYY-MM-DD) |
| `--file-date` | — | today | File creation date for LOCUS line (YYYY-MM-DD) |
| `--email` | — | `mss2ff@ddbj.nig.ac.jp` | Email address for NCBI Entrez API calls |
| `--accession` | `-a` | none | Starting accession number |
| `--no-taxonomy` | — | false | Skip NCBI taxonomy lookup |

#### Accession Number Formats

| Format | Example |
|---|---|
| 2-letter prefix + ≥6 digits | `AP000001` |
| 4-letter prefix + 2-digit version + ≥6 digits | `AAXJ010000001` |
| 6-letter prefix + 2-digit version + ≥6 digits | `AAXJEM010000001` |

Entries are assigned serial numbers sequentially in the order they appear in the annotation file.

## ann_fix Usage

Resolves ddbj-validator findings (`validation_report.json` or `validation_report_details.txt`) directly on a gff2mss `.ann`:
`--detect` lists findings per code with the default operation, `--apply` applies the chosen operations
(`defaults`, or `CODE=OP[:ARG],...` with OP in `misc`, `artificial-location`, `drop`, `overlap-drop`, `overlap-misc`)
and writes `--out`. Untouched rows are preserved byte-for-byte. A report applies only to the `.ann` it was produced from: re-applying it to the fixed file exits 1 without writing (re-validate first). Pass `validation_report.json` from `ddbj-validator --json` (the text `validation_report_details.txt` also works). With a report for several files, ann_fix uses only the findings of the `--ann` file (base name without `.ann`); a text report without that file's section (`1. NAME`) exits 1 without writing. Findings are matched to features by line, feature key, entry name and location.
Defaults: `ANN5320` → `overlap-drop:cds`, `ANN4300` → `misc`, `AXS6810` → `artificial-location` (`low-quality sequence region`), `ANN0120` / `ANN0645` → `collapse-repeats` (undo entry and single-use feature names repeated on every row; join a REFERENCE split over rows, drop an identical one, and list undecidable pairs as `review:`);
`ANN2520` / `ANN2542` are shown as ignorable. ann_fix never runs the validator: re-validate afterwards.

```bash
ddbj-validator ddbj sub -o sub_out -f -j 1 --json
ann_fix --ann sub/NAME.ann --report sub_out/reports/validation_report.json --detect --json
ann_fix --ann sub/NAME.ann --report sub_out/reports/validation_report.json --apply defaults --out sub/NAME.ann
ann_fix --ann sub/NAME.ann --line 12=merge-previous --out sub/NAME.ann        # decisions left as review: (also =drop)
ann_fix --ann sub/NAME.ann --fasta sub/NAME.fasta --short-seqs              # ANN5045 (genome 1000 bp; --min-length 200 for other submissions)
ann_fix --ann sub/NAME.ann --fasta sub/NAME.fasta --drop-short --out sub/NAME.ann --fasta-out sub/NAME.fasta
```

## ann_meta Usage

Reads (`extract`) and rewrites (`apply`) the metadata of an existing `.ann`: COMMON DBLINK / SUBMITTER / REFERENCE /
COMMENT / DATE / ST_COMMENT and each entry's `source` / `TOPOLOGY`. All other rows (gene, CDS, ...) stay byte-identical.

```bash
ann_meta extract --ann NAME.ann --fasta NAME.fasta --entries-out entries.tsv > meta.json   # always JSON
ann_meta apply --ann NAME.ann --common common.json --entries entries.tsv --out NAME.ann \
  --category GNM [--fasta NAME.fasta] [--allow-unknown q1,q2]                               # --out may equal --ann
```

- `--common`: the mss_builder common JSON plus `SOURCE` (source qualifiers), `SOURCE_IDENTIFIER` and `_extra`
  (per COMMON feature, a list of `[name, value]`; `true` = valueless row, `false` = omitted), e.g.
  `{"DBLINK": {"project": "PRJDB1", "sample": "SAMD1"}, "SOURCE": {"organism": "Escherichia coli"}, "_extra": {"COMMENT": [["line", "..."]]}}`
  The shape check is structural only (every field optional; strings, string lists and, in SOURCE, booleans; `null` = not given,
  nothing written). Required items (DBLINK sample, SUBMITTER authors, REFERENCE status values, ...) are not checked, so a
  partially filled COMMON can be saved unchanged. DBLINK aliases (`bioproject`, `biosample`, `sra`, `DRA`,
  `sequence read archive`) are written with the MSS names (one item under two names is `bad_shape`).
  `SOURCE_IDENTIFIER` must be a known (or allowed) qualifier name (`bad_source_identifier`).
- `--common-only`: rewrites only COMMON SUBMITTER / REFERENCE / COMMENT / DATE (DBLINK, ST_COMMENT, source, TOPOLOGY and entry rows are untouched).
  `ann_meta apply --common-only --ann NAME.ann --common common.json --out NAME.ann`. `--common` may hold only those four keys and their `_extra`
  (anything else exits 2 with `not_allowed_with_common_only`). `--entries` / `--category` / `--fasta` / `--allow-unknown` are usage errors (exit 1).
- Entry table TSV: `#seq_id type seq_name status topology ff_definition`, then one column per qualifier; empty = not specified, flags = `yes`.
  A qualifier repeated in an entry (two `/note` rows, ...) gets a repeated column, read and written left to right.
  `yes` under an unknown qualifier is read as a flag (valueless row): it cannot be told from the literal value `yes`
  (a known non-flag qualifier keeps `yes` as its value). Columns `chromosome` / `plasmid` / `organelle` / `segment` /
  `submitter_seqid` / `ff_definition` are `reserved_qualifier` (give the role with `type` / `seq_name`).
- Each entry in `extract`'s JSON carries its own DBLINK (`dblink`: MSS names `project` / `sample` / `sequence_read_archive`, `sample` a string
  when single) and `inherited`, the sorted names of qualifiers whose value came from the COMMON source (roles, `submitter_seqid` and
  `ff_definition` excluded). `apply` ignores both. DBLINK rows that do not fold give an `entry_dblink_extra` note; a second DBLINK in one
  entry gives `repeated_entry_dblink` and is not read.
- `--fasta` checks seq_ids and gives lengths; without it lengths come from existing `1..N` sources. With `--fasta`,
  `extract` lists entries in FASTA order and `apply` inserts an entry that has no rows at its FASTA position (before the next entry).
  Without `--allow-unknown`, the unknown qualifier names already in the input `.ann` are allowed.
- Layout: one COMMON source (`1..E`, `submitter_seqid @@[entry]@@`, as mss_builder's WGS and tsa2mss) when the category is
  WGS / MAG-WGS / ENV / TSA / TSA-ENV and every entry is unplaced without per-entry qualifiers; otherwise one source per entry.
  In the COMMON-source layout an entry whose only rows were its source (a featureless contig) has no rows left, and an
  entry's marker (column 1) moves to its first remaining row; switching back to per-entry sources puts such an entry back
  at its FASTA position. ff_definition is regenerated from type/status for
  GNM / WGS / MAG / MAG-WGS / ENV / TSA / TSA-ENV and written as given for NONE / GENE. Regeneration also happens on a plain
  round trip, so the value can change (e.g. GNM single complete chromosome: `..., complete genome` → `..., chromosome, complete genome`).
- Roles: an entry without `/chromosome` etc. whose ff_definition says `, chromosome` / `complete genome`, or that is circular,
  is read as an unnamed chromosome. For NONE / GENE (MISC, markers, ...) roles, names and topology are written as given and
  the role rules (unplaced = partial and linear, ...) are not checked.
- `_extra` keys must be one of the six COMMON targets (else `bad_shape: not a COMMON target`, exit 2) and names must be non-empty.

Exit codes: `0` success; `1` unreadable input (one line on stderr); `2` input problems — `{"issues": [{"field", "entry", "message"}]}`
on stdout and nothing written (`forbidden_char`, `unknown_qualifier`, `reserved_qualifier`, `bad_source_identifier`, `bad_shape: ...`,
`bad_entries_tsv: ...`, `entry_missing_from_table: ...`).
