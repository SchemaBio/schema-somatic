version 1.2

import "types.wdl"

task QCReport {
    input {
        String prefix
        File fastp_stats
        File xamdst_json
        File gatk_metric
        File hs_metric
        File sry_result
        Int sry_cutoff
        File stats
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail
        python3 - "~{prefix}" "~{fastp_stats}" "~{xamdst_json}" "~{gatk_metric}" "~{hs_metric}" "~{sry_result}" ~{sry_cutoff} "~{stats}" <<'PY'
        import csv
        import json
        import sys
        from pathlib import Path

        sample, fastp, coverage, alignment, capture, sry, cutoff, duplicates = sys.argv[1:]

        def metrics(path):
            lines = iter(Path(path).read_text().splitlines())
            next(line for line in lines if line.startswith("## METRICS CLASS"))
            rows = []
            for line in lines:
                if not line.strip():
                    break
                rows.append(line)
            return list(csv.DictReader(rows, delimiter="\t"))

        raw_coverage = json.loads(Path(coverage).read_text())
        target = raw_coverage["target"]
        insert_size = raw_coverage.get("insert_size", {})
        deduplicated = target.get("coverage_rmdup", {})
        xamdst = {
            "mapped_reads": raw_coverage["total"].get("mapped_reads"),
            "mapped_reads_fraction": raw_coverage["total"].get("mapped_reads_fraction"),
            "insert_size_average": insert_size.get("average"),
            "insert_size_median": insert_size.get("median"),
            "region_length": target.get("region_length"),
            "target_data_fraction_all": target.get("target_data_fraction_all"),
            "average_depth": target.get("average_depth"),
            "average_depth_rmdup": target.get("average_depth_rmdup"),
            "coverage_gt_0x": deduplicated.get("gt_0x"),
            "coverage_gte_30x": deduplicated.get("gte_30x"),
            "coverage_gte_100x": deduplicated.get("gte_100x"),
            "coverage_gte_1000x": deduplicated.get("custom", {}).get("gte_1000x"),
            "coverage_gt_0_2_avg": target.get("coverage", {}).get("gt_0_2_avg"),
        }
        count = int(Path(sry).read_text())
        report = {
            "sample": sample,
            "fastp": json.loads(Path(fastp).read_text())["summary"],
            "coverage": raw_coverage,
            "xamdst": xamdst,
            "alignment": metrics(alignment),
            "capture": metrics(capture),
            "sry_reads": count,
            "sry_cutoff": int(cutoff),
            "sry_above_cutoff": count >= int(cutoff),
            "duplicate_metrics": Path(duplicates).read_text().strip(),
        }
        Path(f"{sample}.qc.json").write_text(json.dumps(report, indent=2) + "\n")
        PY
    >>>

    output {
        File qc_report = "~{prefix}.qc.json"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# 按染色体拆分 VCF（供 Whatshap 等散射并行）
task SplitVcf {
    input {
        File vcf
        File? vcf_tbi
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail

        ln -s "~{vcf}" input.vcf.gz
        idx="~{select_first([vcf_tbi, ""])}"
        if [ -n "$idx" ]; then
            ln -s "$idx" input.vcf.gz.tbi
        elif [ -f "~{vcf}.tbi" ]; then
            ln -s "~{vcf}.tbi" input.vcf.gz.tbi
        else
            bcftools index -t input.vcf.gz
        fi

        for chrom in $(bcftools view -h input.vcf.gz | grep "^##contig" | sed 's/.*ID=\([^,>]*\).*/\1/' | grep -E "^(chr)?([0-9]+|X|Y|MT?)$"); do
            bcftools view input.vcf.gz --regions "$chrom" -O z -o "${chrom}.split.vcf.gz"
            bcftools index -t "${chrom}.split.vcf.gz"
        done
    >>>

    output {
        Array[File] split_vcfs = glob("*.split.vcf.gz")
        Array[File] split_vcf_tbis = glob("*.split.vcf.gz.tbi")
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# 合并多条染色体 VCF（兼容全部为空记录的边界情况）
task UniversalMergeVcfs {
    input {
        String prefix
        Array[File] vcfs
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail

        VCF_ARRAY=(~{sep(" ", vcfs)})
        if [ "${#VCF_ARRAY[@]}" -eq 0 ]; then
            echo "[ERROR] UniversalMergeVcfs received empty vcfs array" >&2
            exit 1
        fi

        : > processed_vcfs.txt
        : > unsorted_list.tmp

        for f in "${VCF_ARRAY[@]}"; do
            fname=$(basename "$f")
            if [[ "$fname" == *.vcf.gz ]] || [[ "$fname" == *.vcf.bgz ]]; then
                ln -sf "$f" "$fname"
            else
                ln -sf "$f" "$fname"
                compressed_name="${fname}.gz"
                bcftools view -O z -o "$compressed_name" "$fname"
                fname="$compressed_name"
            fi
            bcftools index -f -t "$fname"
            echo "$fname" >> processed_vcfs.txt
        done

        while read -r f; do
            INFO=$(bcftools view -H "$f" | head -n 1 | awk '{print $1"\t"$2}' || true)
            if [ -n "$INFO" ]; then
                printf "%s\t%s\n" "$f" "$INFO" >> unsorted_list.tmp
            fi
        done < processed_vcfs.txt

        if [ -s unsorted_list.tmp ]; then
            sort -k2,2V -k3,3n unsorted_list.tmp | cut -f1 > final_vcf_list.txt
            bcftools concat -f final_vcf_list.txt -a -O z -o "~{prefix}.merged.vcf.gz"
        else
            first_vcf=$(head -n 1 processed_vcfs.txt)
            bcftools view -h "$first_vcf" -O z -o "~{prefix}.merged.vcf.gz"
        fi

        bcftools index -f -t "~{prefix}.merged.vcf.gz"
    >>>

    output {
        File merged_vcf = "~{prefix}.merged.vcf.gz"
        File merged_vcf_tbi = "~{prefix}.merged.vcf.gz.tbi"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# 对 propose_variants 输出应用 GATK FilterMutectCalls 对齐的 FILTER 标签
task FilterSomaticVcf {
    input {
        String prefix
        File vcf
        File filter_script
        Boolean is_paired
        Boolean has_germline_resource
        String? tumor_sample_name
        String? normal_sample_name
        Float min_tlod = 6.3
        Float max_population_af = 0.001
        Float max_germline_nlod = 0.0
        Float max_normal_artifact_lod = 0.0
        Float min_allele_fraction = 0.0
        Int min_strand_reads = 1
        Int min_strand_depth = 4
        Float strand_bias_pvalue = 0.001
        Int max_alt_alleles = 2
        Int max_events_in_haplotype = 2
        TaskRuntime runtime_cfg
    }

    String mode_str = if is_paired then "pair" else "single"

    command <<<
        set -euo pipefail

        args=(
            -i "~{vcf}"
            -o "~{prefix}.filtered.vcf"
            --mode "~{mode_str}"
            --min-tlod ~{min_tlod}
            --max-population-af ~{max_population_af}
            --max-germline-nlod ~{max_germline_nlod}
            --max-normal-artifact-lod ~{max_normal_artifact_lod}
            --min-allele-fraction ~{min_allele_fraction}
            --min-strand-reads ~{min_strand_reads}
            --min-strand-depth ~{min_strand_depth}
            --strand-bias-pvalue ~{strand_bias_pvalue}
            --max-alt-alleles ~{max_alt_alleles}
            --max-events-in-haplotype ~{max_events_in_haplotype}
            --summary "~{prefix}.filter_summary.json"
        )

        if [ "~{if has_germline_resource then "true" else "false"}" = "true" ]; then
            args+=(--has-germline-resource)
        fi

        tumor_sm="~{select_first([tumor_sample_name, ""])}"
        if [ -n "$tumor_sm" ]; then
            args+=(--tumor-sample "$tumor_sm")
        fi

        normal_sm="~{select_first([normal_sample_name, ""])}"
        if [ -n "$normal_sm" ]; then
            args+=(--normal-sample "$normal_sm")
        fi

        python3 "~{filter_script}" "${args[@]}"
        bgzip -f "~{prefix}.filtered.vcf"
        tabix -f -p vcf "~{prefix}.filtered.vcf.gz"
    >>>

    output {
        File filtered_vcf = "~{prefix}.filtered.vcf.gz"
        File filtered_vcf_idx = "~{prefix}.filtered.vcf.gz.tbi"
        File filter_summary = "~{prefix}.filter_summary.json"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# 对 Loligo SV/融合断点 VCF 按 EVENT 维度进行过滤标签合并，并导出 PASS 子集供 VepSV 加速注释
task FilterLoligoVcf {
    input {
        String prefix
        File tumor_vcf
        File filter_script
        File? normal_vcf
        File? pon_vcf
        String filter_mode = "auto"
        Int match_dist = 50
        Int min_uniq_frag = 4
        Int min_exact_support = 3
        Int min_paired_pe = 2
        Int min_pe_only = 5
        Int min_clip_only = 6
        Int min_depth = 10
        Float min_af = 0.005
        Float min_mean_mapq = 20.0
        Float max_ambig_frac = 0.5
        Int min_sv_size = 100
        Int min_imprecise_sv_size = 1000
        Float max_dup_frac = 0.85
        Boolean keep_single_breakends = false
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail

        args=(
            -i "~{tumor_vcf}"
            -o "~{prefix}.sv.filtered.vcf"
            --pass-output "~{prefix}.sv.pass.vcf"
            --mode "~{filter_mode}"
            --match-dist ~{match_dist}
            --min-uniq-frag ~{min_uniq_frag}
            --min-exact-support ~{min_exact_support}
            --min-paired-pe ~{min_paired_pe}
            --min-pe-only ~{min_pe_only}
            --min-clip-only ~{min_clip_only}
            --min-depth ~{min_depth}
            --min-af ~{min_af}
            --min-mean-mapq ~{min_mean_mapq}
            --max-ambig-frac ~{max_ambig_frac}
            --min-sv-size ~{min_sv_size}
            --min-imprecise-sv-size ~{min_imprecise_sv_size}
            --max-dup-frac ~{max_dup_frac}
            --summary "~{prefix}.sv.filter_summary.json"
        )

        normal_file="~{select_first([normal_vcf, ""])}"
        if [ -n "$normal_file" ]; then
            args+=(--normal-vcf "$normal_file")
        fi

        pon_file="~{select_first([pon_vcf, ""])}"
        if [ -n "$pon_file" ]; then
            args+=(--pon-vcf "$pon_file")
        fi

        if [ "~{if keep_single_breakends then "true" else "false"}" = "true" ]; then
            args+=(--keep-single-breakends)
        fi

        python3 "~{filter_script}" "${args[@]}"
        bgzip -f "~{prefix}.sv.filtered.vcf"
        tabix -f -p vcf "~{prefix}.sv.filtered.vcf.gz"
        bgzip -f "~{prefix}.sv.pass.vcf"
        tabix -f -p vcf "~{prefix}.sv.pass.vcf.gz"
    >>>

    output {
        File filtered_vcf = "~{prefix}.sv.filtered.vcf.gz"
        File filtered_vcf_idx = "~{prefix}.sv.filtered.vcf.gz.tbi"
        File pass_vcf = "~{prefix}.sv.pass.vcf.gz"
        File pass_vcf_idx = "~{prefix}.sv.pass.vcf.gz.tbi"
        File filter_summary = "~{prefix}.sv.filter_summary.json"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# 将 VepSV 注释后的 VCF 按 EVENT 聚合为单行可读的 SV/融合报告表（含 5'->3' 方向、读码框、互惠与 IGH 增强子劫持注释）
task FormatSvReport {
    input {
        String prefix
        File vcf
        File report_script
        File? igh_regions_json
        Directory? schema_bundle
        String assembly = "GRCh37"
        Int reciprocal_dist = 50
        TaskRuntime runtime_cfg
    }

    Map[String, String] assembly_map = {
        "GRCh38": "hg38",
        "GRCh37": "hg19"
    }
    String? resolved_db_prefix = if contains_key(assembly_map, assembly) then assembly_map[assembly] else None
    String db_prefix = select_first([resolved_db_prefix, "unknown"])
    String? refseq_gtf = if defined(schema_bundle) && db_prefix != "unknown" then join_paths(select_first([schema_bundle]), "~{db_prefix}.ncbiRefSeq.gtf.gz") else None

    command <<<
        set -euo pipefail
        args=(
            -i "~{vcf}"
            -o "~{prefix}.sv.anno.tsv"
            --assembly "~{assembly}"
            --reciprocal-dist ~{reciprocal_dist}
        )
        gtf_file="~{select_first([refseq_gtf, ""])}"
        if [ -n "$gtf_file" ] && [ -f "$gtf_file" ]; then
            args+=(--gtf "$gtf_file")
        fi
        igh_file="~{select_first([igh_regions_json, ""])}"
        if [ -n "$igh_file" ] && [ -f "$igh_file" ]; then
            args+=(--igh-regions "$igh_file")
        fi
        python3 "~{report_script}" "${args[@]}"
    >>>

    output {
        File sv_report = "~{prefix}.sv.anno.tsv"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
