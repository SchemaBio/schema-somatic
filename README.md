# schema-somatic

基于 WDL 1.2 的肿瘤体细胞变异分析流程，采用 `subworkflow` 分层设计；所有任务的镜像、CPU 与内存统一由 `conf/runtime.*.json` 管理（主流程与子流程均不暴露 `threads` 参数）。

## 目录结构

```text
schema-somatic/
├── main_pair.wdl              # 配对样本主流程 (workflow PairCancer)
├── main_tumor_only.wdl        # 肿瘤单样本主流程 (workflow TumorOnlyCancer)
├── subworkflow/
│   ├── sub_bam.wdl            # FASTQ 质控、UMI/常规比对与去重
│   ├── sub_qc.wdl             # 性别检查、覆盖度与 Picard QC 汇总
│   ├── sub_snv.wdl            # SNV/InDel 检测、定相、打标与 VEP 注释
│   ├── sub_sv.wdl             # SV/融合检测、过滤打标与 SV VEP 注释
│   ├── sub_cnv.wdl            # CNVkit 划窗级/片段级分析与 CNVAnno 注释
│   ├── sub_other_1.wdl        # 预留占位
│   └── sub_other_2.wdl        # 预留占位
├── tasks/                     # 原子任务定义（仅保留当前流程使用的任务）
├── scripts/
│   ├── prepare_mskcc_hotspots.py # 将 MSKCC 的 MAF 插入缺失转成标准 VCF
│   ├── filter_somatic_vcf.py  # SNV/InDel FILTER 标签脚本（对齐 GATK FilterMutectCalls）
│   ├── filter_loligo_vcf.py   # Loligo SV/融合按 EVENT 维度过滤打标脚本
│   ├── chemotherapy_sites.py  # 化疗位点分型脚本
│   └── process_bed.py         # BED 染色体名与零长度区间预处理
├── inputs/
│   ├── main_pair.json         # 配对流程输入模板
│   └── main_tumor_only.json   # 单样本流程输入模板
├── conf/
│   ├── runtime.local.json     # 本机资源配置
│   ├── runtime.16C.json       # 16 核服务器配置（主流程默认）
│   ├── runtime.32C.json       # 32 核服务器配置
│   ├── local.cfg              # miniwdl 本机调度配置
│   ├── lsf.cfg                # miniwdl LSF 配置
│   └── slurm.cfg              # miniwdl Slurm 配置
├── data/                      # 静态参考数据（如化疗位点表）
└── test/                      # 本地测试目录（已加入 .gitignore）
```

## 子流程说明

| 子流程 | 主要工具与流程 | 备注 |
| :--- | :--- | :--- |
| `sub_bam.wdl` | `fastp` → (`fgumi extract/fastq` + `bwa` + `fgumi zipper/sort/dedup`) 或 (`bwa` + `fastdup`) | 提供 `umi_struct_1/2` 时自动走 UMI 分支 |
| `sub_qc.wdl` | `samtools` SRY 性别检查、`xamdst`、`gatk CollectQCMetrics`、`QCReport` | 主流程在提供 `bed` 时运行；`sry_sex_cutoff` 默认 `30` |
| `sub_snv.wdl` | `propose_variants` (pair/single) → `whatshap`（按染色体拆分定相）→ `filter_somatic_vcf.py` → `VEP` | 单样本无 PoN 标签；无 germline resource 时不打 `germline` 标签；支持可选热点 VCF |
| `sub_sv.wdl` | `loligo` (tumor / 可选 normal) → `filter_loligo_vcf.py` → `VepSV` | `VepSV` 已移除 SNV 专用插件，保留基因/转录本/外显子/结构域/重叠比例/最近基因及可选 `cytoBand` |
| `sub_cnv.wdl` | `cnvkit` (`access/target/antitarget/coverage/reference/fix/call/segment`) → `CNVAnno` | 同时输出**划窗级**与**片段级**注释表（按精确 `CN = 2 * 2^log2` 默认筛选 `>= 4.0` / `<= 1.0`） |

## 两种主流程对比

| 项目 | `main_pair.wdl` (`PairCancer`) | `main_tumor_only.wdl` (`TumorOnlyCancer`) |
| :--- | :--- | :--- |
| 必填输入 | 11 项（tumor/normal FASTQ、`fasta`、`assembly`、`ref_dir`、`cache_dir`、`schema_bundle`） | 8 项（tumor FASTQ、`fasta`、`assembly`、`ref_dir`、`cache_dir`、`schema_bundle`） |
| SNV PoN | 支持可选 `pon_vcf` / `pon_index` | 不使用（无 `panel_of_normals` 标签） |
| SV 对照 / PoN | 运行 normal `loligo`，可选 `sv_pon_vcf` | 跳过 normal `loligo`，可选 `sv_pon_vcf` |
| CNV 基线 | 由 matched normal 构建 `reference.cnn` | 优先复用可选 `cnvkit_reference`，否则回退 flat reference（需提供 `bed`） |
| 最终输出 | 单一 `summary` JSON (`PairPipelineSummary`) | 单一 `summary` JSON (`TumorOnlyPipelineSummary`) |

`summary` JSON 收拢底层复核产物（BAM/BAI、可选 `bed`、可选 `*_qc`、SNV/SV 过滤后 VCF 与索引、CNV `.cnr`）与最终注释结果（`snv_annotated`、`sv_annotated`、`cnv_segment`、`cnv_bin`）；中间统计与过滤日志仍保留在各子流程 `output` 中供单跑排障。

## 快速开始

### 1. 静态语法检查

```bash
miniwdl check --suppress CommandShellCheck main_pair.wdl
miniwdl check --suppress CommandShellCheck main_tumor_only.wdl
```

### 2. 准备输入与运行

复制 [inputs/main_pair.json](inputs/main_pair.json) 或 [inputs/main_tumor_only.json](inputs/main_tumor_only.json) 到 `test/` 中填写真实路径（`test/` 已被 `.gitignore` 忽略），将 `runtime_config` 指向对应的 `conf/runtime.{local,16C,32C}.json`：

```bash
# 配对样本（本机）
miniwdl run main_pair.wdl \
    --cfg conf/local.cfg \
    -i test/main_pair.json \
    --dir test/out_pair

# 肿瘤单样本（本机）
miniwdl run main_tumor_only.wdl \
    --cfg conf/local.cfg \
    -i test/main_tumor_only.json \
    --dir test/out_tumor_only
```

### 3. GRCh37 的 gnomAD 和 MSKCC 热点

配对和单样本流程在 `assembly = "GRCh37"` 时默认启用 `use_hg19_snv_resources`。
将 `schema_bundle` 指向 hg19 资源目录（本机 WSL 为 `/mnt/e/SchemaBio/database/hg19/schema_bundle`），
原有的四个 VCF 和索引输入可保持 `null`。流程从该目录读取以下文件及同名的 `.tbi` 索引。

| 文件 | 用途 |
| --- | --- |
| `hg19_gnomad.v4.1.filtered.vcf.gz` | 直接作为 `--germline-resource`。优先使用头部声明的 `INFO/AF`，未声明时使用 `INFO/AF_joint`。下游启用 `germline` 过滤标签。 |
| `hg19_mskcc_hotspot.v2.vcf.gz` | 用参考 FASTA 为 MAF 风格的插入、缺失补锚点，校验 REF，排序、左对齐并去重后用于软过滤阶段的热点注释。 |

热点处理采用 [MSKCC 的 MAF 坐标约定](https://github.com/mskcc/vcf2maf/blob/main/maf2vcf.pl)，
忽略未通过过滤的记录，并在任务日志中统计非法或与参考不符的记录。指定 BED 时，
预处理按每个区间两侧各 100 bp 取热点，调用范围仍由原 BED 决定。未提供 BED 时处理全库。
原始数据库文件保持不变。

- `germline_resource_vcf` / `germline_resource_index` 和 `hotspot_vcf` / `hotspot_index` 可分别覆盖默认资源，
  每组必须成对提供。手动传入同名的 MSKCC 原始文件也会执行上述转换，其他自定义热点需为标准 VCF。
- 要关闭自动加载，将 `PairCancer.use_hg19_snv_resources` 或 `TumorOnlyCancer.use_hg19_snv_resources` 设为 `false`。
  显式提供的资源仍会使用。GRCh38 不自动加载上述 hg19 文件。
- 两种模式均传入 `--allow-chr-aliases`。VCF 支持 `1`–`22`、`X`、`Y`、`MT` 与对应
  `chr1`–`chr22`、`chrX`、`chrY`、`chrM` 双向匹配。BED 和 BAM 仍需使用参考的染色体名。

### 4. SNV 候选与热点标记

配对与单样本模式默认开启 `relaxed_snv_candidates`。调用器使用
`--initial-tumor-lod 1.0 --tumor-lod-to-emit 2.0 --genotype-germline-sites --genotype-pon-sites`，
让更多低支持、疑似胚系和 PoN 候选进入复核。设为 `false` 可恢复调用器原参数。
此开关不改变 BED、输入资源或软过滤阈值。调整激活范围可能改变局部组装，比较两次运行时应同时检查新增和消失的 ALT。

配对和单样本模式下，`propose_variants` 均不再按热点库强制分型。仅靠强制分型检出的位点可能不再出现在候选 VCF 中。
启用默认热点库或指定自定义热点库时，软过滤任务对已有候选逐 ALT 写入
`INFO/HOTSPOT_ALT`（Number=A，1 表示命中，0 表示未命中）。匹配时兼容主染色体别名并去除共有的多余前后缀，
自定义 InDel 库请先用相同参考进行左对齐。过滤摘要的 `hotspot_alt_count` 统计命中 ALT 数，未提供库时为 null。
命中仅代表库中存在该等位基因，热点身份不改变 FILTER。
ZhiJi 按 ALT 解析此字段，同时兼容历史位点级 `HOTSPOT` 和 `MSKCC_HOTSPOT` 标记。

## 运行镜像说明

三个 `conf/runtime.*.json` 中的 `ProposeVariants` 使用 `schemabio/propose_variants:latest`，
需要支持染色体别名和 `AF_joint` 的版本（如 `v1.0.0-patch2`）。对照运行请核对镜像 ID。
热点预处理复用 `somatic` 镜像中的 Python、pysam 和 bcftools。

运行前请确认所需镜像已在本地存在或可从仓库拉取（其中 `schemabio/loligo:latest` 需自行构建）。

## 开发约定

- `subworkflow/*.wdl` 使用 `import "../tasks/..."` 相对路径引用任务，不设置默认 `File`/`Directory`（避免 `miniwdl` 禁止 `..` 越界默认路径）。
- 顶层主流程保持输入精简，过滤脚本路径在主流程体内声明，调优参数保留在子流程或 task 默认值中。
- CPU、内存与镜像统一通过 `conf/runtime.*.json` 配置，不新增 `threads` 参数。
