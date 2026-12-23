version 1.2

import "types.wdl"

# 生成 target/antitarget 区间（参考 NCCL_Cancer_Bio：access -> target -> antitarget）。
# 自动去除 excludeble.bed 的 CRLF，并按参考基因组 .fai 统一染色体 chr 前缀。
task CNVKitAntitarget {
    input {
        String prefix
        String fasta
        String assembly
        File? target_bed
        File? ref_flat
        Directory ref_dir
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, fasta)
    Map[String, String] exclude_bed_map = {
        "GRCh38": "/app/cnvkit/data/hg38_excludeble.bed",
        "GRCh37": "/app/cnvkit/data/hg19_excludeble.bed"
    }
    String? resolved_exclude_bed = if contains_key(exclude_bed_map, assembly) then exclude_bed_map[assembly] else None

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

        normalize_bed() {
            local src="$1"
            local dst="$2"
            local want_chr="$3"
            awk -v want_chr="$want_chr" 'BEGIN{FS=OFS="\t"} {
                sub(/\r$/, "")
                if ($0 == "" || $0 ~ /^(#|track|browser)/) next
                if (want_chr == 1) {
                    if ($1 == "MT") $1 = "chrM"
                    else if ($1 !~ /^chr/) $1 = "chr" $1
                } else {
                    if ($1 == "chrM") $1 = "MT"
                    else if ($1 ~ /^chr/) sub(/^chr/, "", $1)
                }
                if (NF >= 3 && $3 == $2) $3 = $2 + 1
                print
            }' "$src" > "$dst"
        }

        normalize_bed "$excludeble_bed" excludeble.norm.bed "$use_chr"
        normalize_bed "$raw_target" target.input.bed "$use_chr"

        cnvkit.py access "~{ref_fasta}" -x excludeble.norm.bed -o access.bed

        ref_flat_file="~{select_first([ref_flat, ""])}"
        if [ -n "$ref_flat_file" ]; then
            cnvkit.py target target.input.bed --annotate "$ref_flat_file" --short-names -o "~{prefix}.target.bed"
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
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail
        cnvkit.py fix "~{target_coverage}" "~{antitarget_coverage}" "~{reference}" -o "~{prefix}.cnvkit.cnr"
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

# 同时执行划窗级（call .cnr）与片段级（segment -> call）拷贝数推断，
# 并按精确 CN = 2 * 2^log2 导出供 CNVAnno 注释的 Amplification/Deletion TSV。
task CNVKitCall {
    input {
        String prefix
        File cnr
        String seg_method = "cbs"
        Float amp_cn_threshold = 4.0
        Float del_cn_threshold = 1.0
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail

        cnvkit.py call "~{cnr}" -o "~{prefix}.bin.call.cns"
        cnvkit.py segment "~{cnr}" -m "~{seg_method}" -p ~{runtime_cfg.cpu} -o "~{prefix}.cns"
        cnvkit.py call "~{prefix}.cns" -o "~{prefix}.call.cns"

        python3 - "~{prefix}.call.cns" "~{prefix}.cnv.segment.tsv" \
            "~{prefix}.bin.call.cns" "~{prefix}.cnv.bin.tsv" \
            ~{amp_cn_threshold} ~{del_cn_threshold} <<'PY'
        import csv
        import math
        import sys

        seg_in, seg_out, bin_in, bin_out, amp_thr, del_thr = sys.argv[1:]
        amp_thr = float(amp_thr)
        del_thr = float(del_thr)

        def export_calls(src, dst):
            out_fields = ["chromosome", "start", "end", "cnv_type", "gene", "log2", "cn", "cn_exact", "depth", "probes", "weight"]
            kept = 0
            with open(src, "r", encoding="utf-8") as fin, open(dst, "w", encoding="utf-8", newline="") as fout:
                reader = csv.DictReader(fin, delimiter="\t")
                writer = csv.writer(fout, delimiter="\t", lineterminator="\n")
                writer.writerow(out_fields)
                if not reader.fieldnames:
                    return 0
                for row in reader:
                    gene = (row.get("gene") or "").strip()
                    if gene == "Antitarget":
                        continue
                    try:
                        start = int(row["start"])
                        end = int(row["end"])
                        log2 = float(row["log2"])
                    except (KeyError, TypeError, ValueError):
                        continue
                    if start < 0 or end <= start or not math.isfinite(log2):
                        continue
                    # 防止极端 log2 值导致幂运算溢出
                    cn_exact = 2.0 * (2.0 ** min(log2, 50.0))
                    if cn_exact >= amp_thr:
                        cnv_type = "Amplification"
                    elif cn_exact <= del_thr:
                        cnv_type = "Deletion"
                    else:
                        continue
                    writer.writerow([
                        row.get("chromosome", ""),
                        start,
                        end,
                        cnv_type,
                        gene,
                        f"{log2:.6f}",
                        row.get("cn", ""),
                        f"{cn_exact:.4f}",
                        row.get("depth", ""),
                        row.get("probes", "1"),
                        row.get("weight", ""),
                    ])
                    kept += 1
            return kept

        seg_n = export_calls(seg_in, seg_out)
        bin_n = export_calls(bin_in, bin_out)
        print(f"Exported {seg_n} segment CNV calls and {bin_n} bin CNV calls (AMP>={amp_thr}, DEL<={del_thr})", file=sys.stderr)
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
