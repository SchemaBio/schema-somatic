version 1.2

import "types.wdl"

# 生成 target/antitarget 区间（对齐 schema-germline：FixBed -> 与 Gencode 带注释 BED 取交集 -> access/antitarget）。
# 自动去除 excludeble.bed 的 CRLF，按参考基因组 .fai 统一染色体 chr 前缀并仅保留主核染色体（1-22, X, Y）。
task CNVKitAntitarget {
    input {
        String prefix
        String fasta
        String assembly
        File? target_bed
        Directory? schema_bundle
        Directory ref_dir
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, fasta)
    Map[String, String] exclude_bed_map = {
        "GRCh38": "/app/cnvkit/data/hg38_excludeble.bed",
        "GRCh37": "/app/cnvkit/data/hg19_excludeble.bed"
    }
    String? resolved_exclude_bed = if contains_key(exclude_bed_map, assembly) then exclude_bed_map[assembly] else None
    String? gencode_target_bed = if defined(schema_bundle) && defined(resolved_exclude_bed) then join_paths(select_first([schema_bundle]), "Gencode.~{assembly}.cnvkit.target.bed") else None

    command <<<
        set -euo pipefail

        excludeble_bed="~{select_first([resolved_exclude_bed, ""])}"
        if [ -z "$excludeble_bed" ]; then
            echo "Unsupported assembly: ~{assembly}" >&2
            exit 1
        fi

        raw_target="~{select_first([target_bed, ""])}"
        if [ -z "$raw_target" ] || [ ! -f "$raw_target" ]; then
            echo "CNVKitAntitarget requires a target BED file when reference_cnn is not provided" >&2
            exit 1
        fi

        # 根据参考基因组染色体命名决定是否保留 chr 前缀
        if [ -f "~{ref_fasta}.fai" ]; then
            first_contig="$(head -n 1 "~{ref_fasta}.fai" | cut -f1)"
        else
            first_contig="$(grep -m 1 '^>' "~{ref_fasta}" | sed 's/^>//; s/[[:space:]].*//')"
        fi

        use_chr=0
        if [[ "$first_contig" == chr* ]]; then
            use_chr=1
        fi

        # 统一 chr 前缀并仅保留主核染色体（1-22, X, Y），过滤 GL*/KI*/alt/random/MT 等补充 contig
        normalize_bed() {
            local src="$1"
            local dst="$2"
            local want_chr="$3"
            awk -v want_chr="$want_chr" 'BEGIN{FS=OFS="\t"} {
                sub(/\r$/, "")
                if ($0 == "" || $0 ~ /^(#|track|browser)/) next
                c = $1
                sub(/^chr/, "", c)
                if (c !~ /^([1-9]|1[0-9]|2[0-2]|X|Y)$/) next
                $1 = (want_chr == 1) ? ("chr" c) : c
                if (NF >= 3 && $3 == $2) $3 = $2 + 1
                print
            }' "$src" > "$dst"
        }

        normalize_bed "$excludeble_bed" excludeble.norm.bed "$use_chr"
        normalize_bed "$raw_target" target.input.bed "$use_chr"

        cnvkit.py access "~{ref_fasta}" -x excludeble.norm.bed -o access.raw.bed
        normalize_bed access.raw.bed access.bed "$use_chr"

        gencode_bed="~{select_first([gencode_target_bed, ""])}"
        if [ -n "$gencode_bed" ] && [ -f "$gencode_bed" ]; then
            normalize_bed "$gencode_bed" gencode.norm.bed "$use_chr"
            bedtools intersect -b target.input.bed -a gencode.norm.bed -wa -u > "~{prefix}.target.bed"
            if [ ! -s "~{prefix}.target.bed" ]; then
                echo "[WARN] Gencode target intersection is empty; falling back to input BED targets." >&2
                cnvkit.py target target.input.bed -o "~{prefix}.target.bed"
            fi
        else
            cnvkit.py target target.input.bed -o "~{prefix}.target.bed"
        fi

        cnvkit.py antitarget "~{prefix}.target.bed" -g access.bed -o "~{prefix}.antitarget.bed"
    >>>

    output {
        File target_bed_out = "~{prefix}.target.bed"
        File antitarget_bed = "~{prefix}.antitarget.bed"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# 单样本提供预建 reference_cnn 时，直接复用其中的 target 与 antitarget 坐标。
task CNVKitExtractBins {
    input {
        File reference
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail
        python3 - "~{reference}" reference.target.bed reference.antitarget.bed <<'PY'
        import csv
        import sys

        ref_path, target_path, anti_path = sys.argv[1:]
        target_count = 0
        anti_count = 0
        with open(ref_path, "r", encoding="utf-8") as fin, \
             open(target_path, "w", encoding="utf-8") as ft, \
             open(anti_path, "w", encoding="utf-8") as fa:
            reader = csv.DictReader(fin, delimiter="\t")
            required = {"chromosome", "start", "end", "gene"}
            if not reader.fieldnames or not required.issubset(reader.fieldnames):
                raise SystemExit(f"Invalid CNVkit reference header: {reader.fieldnames}")
            for row in reader:
                chrom = row["chromosome"]
                start = row["start"]
                end = row["end"]
                gene = row["gene"]
                if gene == "Antitarget":
                    fa.write(f"{chrom}\t{start}\t{end}\t{gene}\n")
                    anti_count += 1
                else:
                    ft.write(f"{chrom}\t{start}\t{end}\t{gene}\n")
                    target_count += 1
        if target_count == 0:
            raise SystemExit("No target bins found in CNVkit reference")
        print(f"Extracted {target_count} target bins and {anti_count} antitarget bins", file=sys.stderr)
        PY
    >>>

    output {
        File target_bed_out = "reference.target.bed"
        File antitarget_bed = "reference.antitarget.bed"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

task CNVKitCoverage {
    input {
        String prefix
        File target_bed
        File antitarget_bed
        File bam
        File bai
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail
        case "~{bai}" in
            *.csi) bai_ext=".csi" ;;
            *) bai_ext=".bai" ;;
        esac
        ln -s "~{bam}" input.bam
        ln -s "~{bai}" "input.bam${bai_ext}"

        cnvkit.py coverage input.bam "~{target_bed}" -o "~{prefix}.targetcoverage.cnn" -p ~{runtime_cfg.cpu}
        cnvkit.py coverage input.bam "~{antitarget_bed}" -o "~{prefix}.antitargetcoverage.cnn" -p ~{runtime_cfg.cpu}
    >>>

    output {
        File target_coverage = "~{prefix}.targetcoverage.cnn"
        File antitarget_coverage = "~{prefix}.antitargetcoverage.cnn"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

task CNVKitReference {
    input {
        String prefix
        String fasta
        Array[File] target_coverages
        Array[File] antitarget_coverages
        Directory ref_dir
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, fasta)

    command <<<
        set -euo pipefail
        cnvkit.py reference -f "~{ref_fasta}" -o "~{prefix}.cnvkit.ref.cnn" \
            ~{sep(" ", target_coverages)} \
            ~{sep(" ", antitarget_coverages)}
    >>>

    output {
        File reference = "~{prefix}.cnvkit.ref.cnn"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

task CNVKitFlatReference {
    input {
        String prefix
        String fasta
        File target_bed
        File antitarget_bed
        Directory ref_dir
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, fasta)

    command <<<
        set -euo pipefail
        cnvkit.py reference -f "~{ref_fasta}" -t "~{target_bed}" -a "~{antitarget_bed}" -o "~{prefix}.cnvkit.flat.ref.cnn"
    >>>

    output {
        File reference = "~{prefix}.cnvkit.flat.ref.cnn"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

task CNVKitFix {
    input {
        String prefix
        File target_coverage
        File antitarget_coverage
        File reference
        Float gc_min_fraction = 0.20
        Float gc_max_fraction = 0.80
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail
        # CNVkit 默认 GC_MAX_FRACTION=0.70 会丢弃 CDKN2A Exon2 (72.2% GC) 与 CDKN2B 全部外显子 (72.3%-72.9% GC)。
        # 通过 cnvlib 接口在固定流程内放宽至 [0.20, 0.80]（其余去偏/权重逻辑与 `cnvkit.py fix` 完全一致）。
        python3 - "~{target_coverage}" "~{antitarget_coverage}" "~{reference}" "~{prefix}.cnvkit.cnr" \
            ~{gc_min_fraction} ~{gc_max_fraction} <<'PY'
        import logging
        import sys
        import cnvlib
        from cnvlib import fix, params
        from skgenome import tabio

        logging.basicConfig(level=logging.INFO, format="%(message)s")
        target_path, anti_path, ref_path, out_path, gc_min_s, gc_max_s = sys.argv[1:]
        params.GC_MIN_FRACTION = float(gc_min_s)
        params.GC_MAX_FRACTION = float(gc_max_s)

        target_raw = cnvlib.read(target_path)
        anti_raw = cnvlib.read(anti_path)
        ref_arr = cnvlib.read(ref_path)
        fixed = fix.do_fix(target_raw, anti_raw, ref_arr)
        tabio.write(fixed, out_path, "tab")
        PY
    >>>

    output {
        File cnvkit_cnr = "~{prefix}.cnvkit.cnr"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# 同时执行划窗级（call .cnr）与片段级（segment --drop-low-coverage -> call）拷贝数推断：
# 1. 自动通过 cnvkit.py sex 识别样本性别并传入 -x，修正男性 chrX 单倍体基线、跳过女性 chrY；
# 2. 仅保留标准主核染色体（1-22, X, Y），过滤 GL*/KI*/alt/random/MT 等补充 contig；
# 3. 片段级与划窗级采用独立阈值（片段级多探针低方差、支持中等拷贝数/低纯度扩增与杂合缺失；划窗级作局灶外显子级补充）。
task CNVKitCall {
    input {
        String prefix
        File cnr
        String seg_method = "cbs"
        Boolean drop_low_coverage = true
        Float amp_cn_threshold = 3.0
        Float del_cn_threshold = 1.2
        Float bin_amp_cn_threshold = 3.5
        Float bin_del_cn_threshold = 1.0
        Int min_segment_probes = 3
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail

        # 从 cnr 推断样本性别（Male/Female），无需依赖 panel 是否覆盖 SRY
        raw_sex="$(cnvkit.py sex "~{cnr}" 2>/dev/null | awk 'NR==2 {print tolower($2)}' || true)"
        call_bin_args=("~{cnr}" -o "~{prefix}.bin.call.cns")
        call_seg_args=("~{prefix}.cns" -o "~{prefix}.call.cns")
        if [ "$raw_sex" = "male" ] || [ "$raw_sex" = "female" ]; then
            sample_sex="$raw_sex"
            call_bin_args+=(-x "$sample_sex")
            call_seg_args+=(-x "$sample_sex")
        fi
        echo "Inferred sample sex from cnr: ${sample_sex}" >&2

        seg_args=(-m "~{seg_method}" -p ~{runtime_cfg.cpu} -o "~{prefix}.cns")
        if [ "~{if drop_low_coverage then "true" else "false"}" = "true" ]; then
            seg_args+=(--drop-low-coverage)
        fi

        cnvkit.py call "${call_bin_args[@]}"
        cnvkit.py segment "~{cnr}" "${seg_args[@]}"
        cnvkit.py call "${call_seg_args[@]}"

        python3 - "~{prefix}.call.cns" "~{prefix}.cnv.segment.tsv" \
            "~{prefix}.bin.call.cns" "~{prefix}.cnv.bin.tsv" \
            ~{amp_cn_threshold} ~{del_cn_threshold} \
            ~{bin_amp_cn_threshold} ~{bin_del_cn_threshold} \
            ~{min_segment_probes} "$sample_sex" <<'PY'
        import csv
        import math
        import re
        import sys

        (
            seg_in,
            seg_out,
            bin_in,
            bin_out,
            seg_amp_s,
            seg_del_s,
            bin_amp_s,
            bin_del_s,
            min_probes_s,
            sample_sex,
        ) = sys.argv[1:]
        seg_amp_thr = float(seg_amp_s)
        seg_del_thr = float(seg_del_s)
        bin_amp_thr = float(bin_amp_s)
        bin_del_thr = float(bin_del_s)
        min_seg_probes = int(min_probes_s)

        PRIMARY_RE = re.compile(r"^([1-9]|1[0-9]|2[0-2]|X|Y)$")

        def norm_primary(chrom: str):
            c = chrom[3:] if chrom.startswith("chr") else chrom
            return c if PRIMARY_RE.match(c) else None

        def export_calls(src, dst, amp_thr, del_thr, min_probes):
            out_fields = ["chromosome", "start", "end", "cnv_type", "gene", "log2", "cn", "cn_exact", "depth", "probes", "weight"]
            kept = 0
            with open(src, "r", encoding="utf-8") as fin, open(dst, "w", encoding="utf-8", newline="") as fout:
                reader = csv.DictReader(fin, delimiter="\t")
                writer = csv.writer(fout, delimiter="\t", lineterminator="\n")
                writer.writerow(out_fields)
                if not reader.fieldnames:
                    return 0
                for row in reader:
                    raw_chrom = (row.get("chromosome") or "").strip()
                    norm_c = norm_primary(raw_chrom)
                    if norm_c is None:
                        continue
                    gene = (row.get("gene") or "").strip()
                    if gene == "Antitarget":
                        continue
                    try:
                        start = int(row["start"])
                        end = int(row["end"])
                        log2 = float(row["log2"])
                        probes = int(float(row.get("probes") or 1))
                    except (KeyError, TypeError, ValueError):
                        continue
                    if start < 0 or end <= start or not math.isfinite(log2):
                        continue
                    if probes < min_probes:
                        continue

                    # CNVkit 默认构建女性二倍体参考（X 参考倍性=2，Y 参考倍性=1）。
                    if norm_c == "Y":
                        if sample_sex != "male":
                            continue
                        ref_cn, exp_cn = 1.0, 1.0
                    elif norm_c == "X":
                        ref_cn = 2.0
                        exp_cn = 1.0 if sample_sex == "male" else 2.0
                    else:
                        ref_cn, exp_cn = 2.0, 2.0

                    # 防止极端 log2 值导致幂运算溢出
                    cn_exact = ref_cn * (2.0 ** min(log2, 50.0))
                    if exp_cn == 2.0:
                        eff_amp = amp_thr
                        eff_del = del_thr
                    else:
                        # 男性单倍体 X/Y：至少 +1 完整拷贝（>=2.0）判扩增；<=0.5x 期望倍性判纯合缺失
                        eff_amp = max(amp_thr * 0.5, 2.0)
                        eff_del = del_thr * 0.5

                    if cn_exact >= eff_amp:
                        cnv_type = "Amplification"
                    elif cn_exact <= eff_del:
                        cnv_type = "Deletion"
                    else:
                        continue
                    writer.writerow([
                        raw_chrom,
                        start,
                        end,
                        cnv_type,
                        gene,
                        f"{log2:.6f}",
                        row.get("cn", ""),
                        f"{cn_exact:.4f}",
                        row.get("depth", ""),
                        str(probes),
                        row.get("weight", ""),
                    ])
                    kept += 1
            return kept

        seg_n = export_calls(seg_in, seg_out, seg_amp_thr, seg_del_thr, min_seg_probes)
        bin_n = export_calls(bin_in, bin_out, bin_amp_thr, bin_del_thr, 1)
        print(
            f"Exported {seg_n} segment CNV calls (AMP>={seg_amp_thr}, DEL<={seg_del_thr}, probes>={min_seg_probes}) "
            f"and {bin_n} bin CNV calls (AMP>={bin_amp_thr}, DEL<={bin_del_thr}) [sex={sample_sex}]",
            file=sys.stderr,
        )
        PY
    >>>

    output {
        File segments_cns = "~{prefix}.cns"
        File segment_call_cns = "~{prefix}.call.cns"
        File bin_call_cns = "~{prefix}.bin.call.cns"
        File segment_tsv = "~{prefix}.cnv.segment.tsv"
        File bin_tsv = "~{prefix}.cnv.bin.tsv"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
