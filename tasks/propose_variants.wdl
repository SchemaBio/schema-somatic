version 1.2

import "types.wdl"

# propose_variants（Permutect v1.0.0-patch2，支持染色体别名和 gnomAD AF_joint）
# 维护单样本（tumor-only）与配对样本（tumor-normal）两个模式。
# 备注：germline_resource 与 panel_of_normals 要求索引与 VCF 同目录，因此通过软链保证配对路径。

# MSKCC 原始 VCF 含 MAF 的 "-" 表示法，需要按参考序列补齐锚点。
task PrepareMskccHotspots {
    input {
        File hotspot_script
        File vcf
        File vcf_index
        File? bed
        Directory ref_dir
        String fasta
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, fasta)

    command <<<
        set -euo pipefail
        ln -s "~{vcf}" input.vcf.gz
        case "~{vcf_index}" in
            *.csi) ln -s "~{vcf_index}" input.vcf.gz.csi ;;
            *.tbi) ln -s "~{vcf_index}" input.vcf.gz.tbi ;;
            *) echo "Expected a .tbi or .csi index for MSKCC hotspots" >&2; exit 1 ;;
        esac
        python3 "~{hotspot_script}" input.vcf.gz "~{ref_fasta}" "~{select_first([bed, ""])}"
    >>>

    output {
        File prepared = "hotspot.vcf.gz"
        File prepared_index = "hotspot.vcf.gz.tbi"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

task ProposeVariantsSingle {
    input {
        String prefix
        File tumor_bam
        File tumor_bai
        File? bed
        String fasta
        Directory ref_dir
        File? germline_resource_vcf
        File? germline_resource_index
        File? pon_vcf
        File? pon_index
        File? hotspot_vcf
        File? hotspot_index
        Int max_reads_per_alignment_start = 0
        Boolean relaxed_snv_candidates = true
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, fasta)

    command <<<
        set -euo pipefail

        args=(
            --allow-chr-aliases
            -R "~{ref_fasta}"
            -I "~{tumor_bam}"
            --read-index "~{tumor_bai}"
            -O "~{prefix}.unfiltered.vcf.gz"
            --max-reads-per-alignment-start ~{max_reads_per_alignment_start}
            --threads ~{runtime_cfg.cpu}
        )

        if [ "~{relaxed_snv_candidates}" = "true" ]; then
            args+=(--initial-tumor-lod 1.0 --tumor-lod-to-emit 2.0
                   --genotype-germline-sites --genotype-pon-sites)
        fi

        bed_file="~{select_first([bed, ""])}"
        if [ -n "$bed_file" ]; then
            args+=(-L "$bed_file")
        fi

        germline_vcf="~{select_first([germline_resource_vcf, ""])}"
        germline_idx="~{select_first([germline_resource_index, ""])}"
        if [ -n "$germline_vcf" ] || [ -n "$germline_idx" ]; then
            if [ -z "$germline_vcf" ] || [ -z "$germline_idx" ]; then
                echo "[ERROR] germline_resource_vcf and germline_resource_index must be provided together." >&2
                exit 1
            fi
            case "$germline_idx" in
                *.csi) g_ext=".csi" ;;
                *) g_ext=".tbi" ;;
            esac
            ln -s "$germline_vcf" germline.vcf.gz
            ln -s "$germline_idx" "germline.vcf.gz${g_ext}"
            args+=(--germline-resource germline.vcf.gz)
        fi

        pon_file="~{select_first([pon_vcf, ""])}"
        pon_idx="~{select_first([pon_index, ""])}"
        if [ -n "$pon_file" ] || [ -n "$pon_idx" ]; then
            if [ -z "$pon_file" ] || [ -z "$pon_idx" ]; then
                echo "[ERROR] pon_vcf and pon_index must be provided together." >&2
                exit 1
            fi
            case "$pon_idx" in
                *.csi) p_ext=".csi" ;;
                *) p_ext=".tbi" ;;
            esac
            ln -s "$pon_file" pon.vcf.gz
            ln -s "$pon_idx" "pon.vcf.gz${p_ext}"
            args+=(--panel-of-normals pon.vcf.gz)
        fi

        hotspot_file="~{select_first([hotspot_vcf, ""])}"
        hotspot_idx="~{select_first([hotspot_index, ""])}"
        if [ -n "$hotspot_file" ] || [ -n "$hotspot_idx" ]; then
            if [ -z "$hotspot_file" ] || [ -z "$hotspot_idx" ]; then
                echo "[ERROR] hotspot_vcf and hotspot_index must be provided together." >&2
                exit 1
            fi
            case "$hotspot_idx" in
                *.csi) h_ext=".csi" ;;
                *) h_ext=".tbi" ;;
            esac
            ln -s "$hotspot_file" alleles.vcf.gz
            ln -s "$hotspot_idx" "alleles.vcf.gz${h_ext}"
            args+=(--alleles alleles.vcf.gz)
        fi

        propose_variants "${args[@]}"
    >>>

    output {
        File unfiltered_vcf = "~{prefix}.unfiltered.vcf.gz"
        File unfiltered_vcf_idx = "~{prefix}.unfiltered.vcf.gz.tbi"
        File stats = "~{prefix}.unfiltered.vcf.gz.stats"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

task ProposeVariantsPair {
    input {
        String prefix
        File tumor_bam
        File tumor_bai
        File normal_bam
        File normal_bai
        File? bed
        String fasta
        Directory ref_dir
        File? germline_resource_vcf
        File? germline_resource_index
        File? pon_vcf
        File? pon_index
        File? hotspot_vcf
        File? hotspot_index
        Int max_reads_per_alignment_start = 0
        Boolean relaxed_snv_candidates = true
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, fasta)

    command <<<
        set -euo pipefail

        args=(
            --allow-chr-aliases
            -R "~{ref_fasta}"
            -I "~{tumor_bam}"
            -I "~{normal_bam}"
            --normal-input "~{normal_bam}"
            --read-index "~{tumor_bai}"
            --read-index "~{normal_bai}"
            -O "~{prefix}.unfiltered.vcf.gz"
            --max-reads-per-alignment-start ~{max_reads_per_alignment_start}
            --threads ~{runtime_cfg.cpu}
        )

        if [ "~{relaxed_snv_candidates}" = "true" ]; then
            args+=(--initial-tumor-lod 1.0 --tumor-lod-to-emit 2.0
                   --genotype-germline-sites --genotype-pon-sites)
        fi

        bed_file="~{select_first([bed, ""])}"
        if [ -n "$bed_file" ]; then
            args+=(-L "$bed_file")
        fi

        germline_vcf="~{select_first([germline_resource_vcf, ""])}"
        germline_idx="~{select_first([germline_resource_index, ""])}"
        if [ -n "$germline_vcf" ] || [ -n "$germline_idx" ]; then
            if [ -z "$germline_vcf" ] || [ -z "$germline_idx" ]; then
                echo "[ERROR] germline_resource_vcf and germline_resource_index must be provided together." >&2
                exit 1
            fi
            case "$germline_idx" in
                *.csi) g_ext=".csi" ;;
                *) g_ext=".tbi" ;;
            esac
            ln -s "$germline_vcf" germline.vcf.gz
            ln -s "$germline_idx" "germline.vcf.gz${g_ext}"
            args+=(--germline-resource germline.vcf.gz)
        fi

        pon_file="~{select_first([pon_vcf, ""])}"
        pon_idx="~{select_first([pon_index, ""])}"
        if [ -n "$pon_file" ] || [ -n "$pon_idx" ]; then
            if [ -z "$pon_file" ] || [ -z "$pon_idx" ]; then
                echo "[ERROR] pon_vcf and pon_index must be provided together." >&2
                exit 1
            fi
            case "$pon_idx" in
                *.csi) p_ext=".csi" ;;
                *) p_ext=".tbi" ;;
            esac
            ln -s "$pon_file" pon.vcf.gz
            ln -s "$pon_idx" "pon.vcf.gz${p_ext}"
            args+=(--panel-of-normals pon.vcf.gz)
        fi

        hotspot_file="~{select_first([hotspot_vcf, ""])}"
        hotspot_idx="~{select_first([hotspot_index, ""])}"
        if [ -n "$hotspot_file" ] || [ -n "$hotspot_idx" ]; then
            if [ -z "$hotspot_file" ] || [ -z "$hotspot_idx" ]; then
                echo "[ERROR] hotspot_vcf and hotspot_index must be provided together." >&2
                exit 1
            fi
            case "$hotspot_idx" in
                *.csi) h_ext=".csi" ;;
                *) h_ext=".tbi" ;;
            esac
            ln -s "$hotspot_file" alleles.vcf.gz
            ln -s "$hotspot_idx" "alleles.vcf.gz${h_ext}"
            args+=(--alleles alleles.vcf.gz)
        fi

        propose_variants "${args[@]}"
    >>>

    output {
        File unfiltered_vcf = "~{prefix}.unfiltered.vcf.gz"
        File unfiltered_vcf_idx = "~{prefix}.unfiltered.vcf.gz.tbi"
        File stats = "~{prefix}.unfiltered.vcf.gz.stats"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
