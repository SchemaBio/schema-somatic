version 1.2

import "types.wdl"

# 前置 BED 修正（对齐 schema-germline/FixBed）：去 chr 前缀、chrM->MT、修正零长度区间与 CRLF
task FixBed {
    input {
        File bed
        File fix_bed_script
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail
        python3 "~{fix_bed_script}" -i "~{bed}" -o fixed.bed
    >>>

    output {
        File fixed_bed = "fixed.bed"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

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
        File? fingerprint_result
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail
        python3 - "~{prefix}" "~{fastp_stats}" "~{xamdst_json}" "~{gatk_metric}" "~{hs_metric}" "~{sry_result}" ~{sry_cutoff} "~{stats}" "~{select_first([fingerprint_result, ""])}" <<'PY'
        import csv
        import json
        import sys
        from pathlib import Path

        sample, fastp, coverage, alignment, capture, sry, cutoff, duplicates, fingerprint_path = sys.argv[1:]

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
            "coverage_gte_200x": deduplicated.get("custom", {}).get("gte_200x"),
            "coverage_gte_500x": deduplicated.get("custom", {}).get("gte_500x"),
            "coverage_gte_1000x": deduplicated.get("custom", {}).get("gte_1000x"),
            "coverage_gte_3000x": deduplicated.get("custom", {}).get("gte_3000x"),
            "coverage_gte_10000x": deduplicated.get("custom", {}).get("gte_10000x"),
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
        if fingerprint_path and Path(fingerprint_path).is_file():
            report["fingerprint"] = json.loads(Path(fingerprint_path).read_text(encoding="utf-8"))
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
        File? hotspot_vcf
        Boolean has_germline_resource
        String? tumor_sample_name
        String? normal_sample_name
        Float min_tlod = 6.3
        Float max_population_af = 0.001
        Float max_germline_nlod = 0.0
        Float pair_germline_nlod_guard = 2.2
        Float max_normal_artifact_lod = 0.0
        Int min_normal_artifact_alt = 2
        Float max_normal_artifact_ratio = 0.2
        Float min_allele_fraction = 0.01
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
            --pair-germline-nlod-guard ~{pair_germline_nlod_guard}
            --max-normal-artifact-lod ~{max_normal_artifact_lod}
            --min-normal-artifact-alt ~{min_normal_artifact_alt}
            --max-normal-artifact-ratio ~{max_normal_artifact_ratio}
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

        hotspot_file="~{select_first([hotspot_vcf, ""])}"
        if [ -n "$hotspot_file" ]; then
            args+=(--hotspot-vcf "$hotspot_file")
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

# 对 Loligo SV/融合断点 VCF 按 EVENT 维度进行过滤标签合并（软过滤）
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
    >>>

    output {
        File filtered_vcf = "~{prefix}.sv.filtered.vcf.gz"
        File filtered_vcf_idx = "~{prefix}.sv.filtered.vcf.gz.tbi"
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

# Pengelly 24 SNP 样本指纹检测（对齐 schema-germline/FingerPrint）
task FingerPrint {
    input {
        String prefix
        File bam
        File bai
        String fasta
        String assembly
        Directory ref_dir
        File fingerprint_script
        File snp_file
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, fasta)
    Map[String, String] assembly_map = {
        "GRCh38": "grch38",
        "GRCh37": "grch37"
    }
    String? resolved_assembly = if contains_key(assembly_map, assembly) then assembly_map[assembly] else None

    command <<<
        set -euo pipefail
        fix_assembly="~{select_first([resolved_assembly, ""])}"
        if [ -z "$fix_assembly" ]; then
            echo "Unsupported assembly: ~{assembly}" >&2
            exit 1
        fi

        case "~{bai}" in
            *.csi) bai_ext=".csi" ;;
            *) bai_ext=".bai" ;;
        esac
        ln -s "~{bam}" input.bam
        ln -s "~{bai}" "input.bam${bai_ext}"

        python3 "~{fingerprint_script}" \
            -b input.bam \
            -f "~{ref_fasta}" \
            -s "~{snp_file}" \
            -a "$fix_assembly" \
            -t ~{runtime_cfg.cpu} \
            --format json \
            -o "~{prefix}.fingerprint.json"
    >>>

    output {
        File fingerprint_json = "~{prefix}.fingerprint.json"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# 轻量级 Tumor-Normal 配对样本一致性检测（均匀抽样常染色体目标区 + 联合 mpileup，无需外置 SNP 库）
task PairConcordance {
    input {
        String prefix
        String normal_prefix
        File tumor_bam
        File tumor_bai
        File normal_bam
        File normal_bai
        File? bed
        File? snv_vcf
        String fasta
        Directory ref_dir
        File concordance_script
        Int max_bases = 150000
        Int min_dp = 30
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, fasta)

    command <<<
        set -euo pipefail
        link_bam() {
            local bam_src="$1"
            local bai_src="$2"
            local dst="$3"
            local ext=".bai"
            case "$bai_src" in
                *.csi) ext=".csi" ;;
            esac
            ln -s "$bam_src" "$dst"
            ln -s "$bai_src" "${dst}${ext}"
        }
        link_bam "~{tumor_bam}" "~{tumor_bai}" tumor.bam
        link_bam "~{normal_bam}" "~{normal_bai}" normal.bam

        args=(
            --tumor-bam tumor.bam
            --normal-bam normal.bam
            --fasta "~{ref_fasta}"
            --tumor-sample "~{prefix}"
            --normal-sample "~{normal_prefix}"
            --max-bases ~{max_bases}
            --min-dp ~{min_dp}
            --threads ~{runtime_cfg.cpu}
            --output-json "~{prefix}.pair_concordance.json"
            --output-tsv "~{prefix}.pair_concordance.sites.tsv"
        )
        bed_file="~{select_first([bed, ""])}"
        if [ -n "$bed_file" ] && [ -f "$bed_file" ]; then
            args+=(--bed "$bed_file")
        fi
        vcf_file="~{select_first([snv_vcf, ""])}"
        if [ -n "$vcf_file" ] && [ -f "$vcf_file" ]; then
            args+=(--snv-vcf "$vcf_file")
        fi

        python3 "~{concordance_script}" "${args[@]}"
    >>>

    output {
        File report = "~{prefix}.pair_concordance.json"
        File sites_tsv = "~{prefix}.pair_concordance.sites.tsv"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# 基于 SNV 模块输出 VCF 的 BAF（纯合 ALT REF 比例 + 杂合 BAF 分布）评估交叉污染；
# Pair 模式下当 VCF 中胚系纯合位点不足时，自动复用 PairConcordance 的胚系位点表补齐。
task EstimateContamination {
    input {
        String prefix
        File vcf
        File? supplement_sites_tsv
        File contamination_script
        Int min_dp = 30
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail
        args=(
            -i "~{vcf}"
            --sample "~{prefix}"
            --min-dp ~{min_dp}
            --output-json "~{prefix}.contamination.json"
            --output-tsv "~{prefix}.contamination.baf.tsv"
        )
        sup_file="~{select_first([supplement_sites_tsv, ""])}"
        if [ -n "$sup_file" ] && [ -f "$sup_file" ]; then
            args+=(--supplement-sites-tsv "$sup_file")
        fi
        python3 "~{contamination_script}" "${args[@]}"
    >>>

    output {
        File report = "~{prefix}.contamination.json"
        File sites_tsv = "~{prefix}.contamination.baf.tsv"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# 基因水平（HOM_DEL/HET_DEL/GAIN/AMP，如 CDKN2A/CDKN2B 纯合/杂合缺失）及外显子水平（如 EGFR Exon25-27 缺失）CNV 判定
task CallGeneExonCnv {
    input {
        String prefix
        File cnr
        File caller_script
        Directory? schema_bundle
        String assembly = "GRCh37"
        Float hom_del_cn = 0.70
        Float het_del_cn = 1.35
        Float gain_cn = 2.80
        Float amp_cn = 4.00
        TaskRuntime runtime_cfg
    }

    String? gencode_bed = if defined(schema_bundle) then join_paths(select_first([schema_bundle]), "Gencode.~{assembly}.cnvkit.target.bed") else None

    command <<<
        set -euo pipefail
        args=(
            --sample "~{prefix}"
            --cnr "~{cnr}"
            --hom-del-cn ~{hom_del_cn}
            --het-del-cn ~{het_del_cn}
            --gain-cn ~{gain_cn}
            --amp-cn ~{amp_cn}
            --emit-all
            --out-prefix "~{prefix}"
        )
        gbed="~{select_first([gencode_bed, ""])}"
        if [ -n "$gbed" ] && [ -f "$gbed" ]; then
            args+=(--gencode-bed "$gbed")
        fi
        python3 "~{caller_script}" "${args[@]}"
    >>>

    output {
        File gene_cnv_tsv = "~{prefix}.cnv.gene.tsv"
        File exon_cnv_tsv = "~{prefix}.cnv.exon.tsv"
        File gene_cnv_all_tsv = "~{prefix}.cnv.gene.all.tsv"
        File exon_cnv_all_tsv = "~{prefix}.cnv.exon.all.tsv"
        File summary_json = "~{prefix}.cnv.gene_exon.json"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# 染色体臂水平扩增/缺失、片段级 LOH/cnLOH 与 HRD GIS（HRD-LOH + LST + TAI）联合分析
task AnalyzeLohArmHrd {
    input {
        String prefix
        File cnr
        File cns
        String assembly = "GRCh37"
        Directory? schema_bundle
        File? pair_concordance_tsv
        File? snv_vcf
        File analyzer_script
        TaskRuntime runtime_cfg
    }

    Map[String, String] assembly_map = {
        "GRCh38": "hg38",
        "GRCh37": "hg19"
    }
    String? resolved_db_prefix = if contains_key(assembly_map, assembly) then assembly_map[assembly] else None
    String db_prefix = select_first([resolved_db_prefix, "unknown"])
    String? cytoband_bed = if defined(schema_bundle) && db_prefix != "unknown" then join_paths(select_first([schema_bundle]), "~{db_prefix}_cytoBand.bed.gz") else None

    command <<<
        set -euo pipefail
        args=(
            --sample "~{prefix}"
            --cnr "~{cnr}"
            --cns "~{cns}"
            --assembly "~{assembly}"
            --out-prefix "~{prefix}"
        )
        cyto="~{select_first([cytoband_bed, ""])}"
        if [ -n "$cyto" ] && [ -f "$cyto" ]; then
            args+=(--cytoband "$cyto")
        fi
        pc_tsv="~{select_first([pair_concordance_tsv, ""])}"
        if [ -n "$pc_tsv" ] && [ -f "$pc_tsv" ]; then
            args+=(--pair-concordance-tsv "$pc_tsv")
        fi
        vcf_f="~{select_first([snv_vcf, ""])}"
        if [ -n "$vcf_f" ] && [ -f "$vcf_f" ]; then
            args+=(--snv-vcf "$vcf_f")
        fi
        python3 "~{analyzer_script}" "${args[@]}"
    >>>

    output {
        File arm_cnv_tsv = "~{prefix}.arm_cnv.tsv"
        File arm_cnv_json = "~{prefix}.arm_cnv.json"
        File loh_tsv = "~{prefix}.loh.tsv"
        File loh_json = "~{prefix}.loh.json"
        File hrd_json = "~{prefix}.hrd.json"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# 将 SNV 注释 VCF、SV 报告、基因级 CNV 与臂水平 CNV 自动整理为 LymphgenRS 输入 JSON
task BuildLymphgenInput {
    input {
        String prefix
        File snv_annotated_vcf
        File? sv_report
        File? gene_cnv_tsv
        File? arm_cnv_tsv
        File? target_bed
        File builder_script
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail
        args=(
            --snv-vcf "~{snv_annotated_vcf}"
            -o "~{prefix}.lymphgen.input.json"
        )
        sv_f="~{select_first([sv_report, ""])}"
        if [ -n "$sv_f" ] && [ -f "$sv_f" ]; then
            args+=(--sv-report "$sv_f")
        fi
        gcnv_f="~{select_first([gene_cnv_tsv, ""])}"
        if [ -n "$gcnv_f" ] && [ -f "$gcnv_f" ]; then
            args+=(--gene-cnv "$gcnv_f")
        fi
        acnv_f="~{select_first([arm_cnv_tsv, ""])}"
        if [ -n "$acnv_f" ] && [ -f "$acnv_f" ]; then
            args+=(--arm-cnv "$acnv_f")
        fi
        tbed_f="~{select_first([target_bed, ""])}"
        if [ -n "$tbed_f" ] && [ -f "$tbed_f" ]; then
            args+=(--target-bed "$tbed_f")
        fi
        python3 "~{builder_script}" "${args[@]}"
    >>>

    output {
        File lymphgen_input_json = "~{prefix}.lymphgen.input.json"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
