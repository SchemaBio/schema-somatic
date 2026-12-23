version 1.2

import "types.wdl"

# pzweuj/Loligo v0.0.1 DNA SV / 融合断点发现引擎（单样本 BAM/CRAM 输入，输出 BGZF 压缩 VCF 4.2）。
# 退出码：0=complete，1=failed，2=incomplete（触及内存或 cluster work-budget 上限）。
task LoligoCall {
    input {
        String prefix
        File bam
        File bai
        String fasta
        Directory ref_dir
        File? bed
        String pe_mode = "hybrid"
        String regions_mode = "any"
        Boolean no_single_breakends = true
        Boolean symbolic_sv = false
        String memory_limit = "4G"
        Int min_support = 3
        Int min_pe_support = 4
        Int min_clip_support = 5
        Float min_mean_mapq = 10.0
        Float min_af = 0.001
        Int min_sv_size = 50
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, fasta)

    command <<<
        set -euo pipefail
        mkdir -p ./tmp

        case "~{bai}" in
            *.csi) bai_ext=".csi" ;;
            *) bai_ext=".bai" ;;
        esac
        ln -s "~{bam}" input.bam
        ln -s "~{bai}" "input.bam${bai_ext}"

        args=(
            call
            -i input.bam
            -r "~{ref_fasta}"
            --pe-mode "~{pe_mode}"
            --sample "~{prefix}"
            --threads ~{runtime_cfg.cpu}
            --memory-limit "~{memory_limit}"
            --temp-dir ./tmp
            --min-support ~{min_support}
            --min-pe-support ~{min_pe_support}
            --min-clip-support ~{min_clip_support}
            --min-mean-mapq ~{min_mean_mapq}
            --min-af ~{min_af}
            --min-sv-size ~{min_sv_size}
            -o "~{prefix}.loligo.vcf.gz"
        )

        bed_file="~{select_first([bed, ""])}"
        if [ -n "$bed_file" ]; then
            args+=(-b "$bed_file" --regions-mode "~{regions_mode}")
        fi

        if [ "~{if no_single_breakends then "true" else "false"}" = "true" ]; then
            args+=(--no-single-breakends)
        fi

        if [ "~{if symbolic_sv then "true" else "false"}" = "true" ]; then
            args+=(--symbolic-sv)
        fi

        rc=0
        loligo "${args[@]}" || rc=$?
        rm -rf ./tmp

        if [ "$rc" -eq 2 ]; then
            echo "[ERROR] loligo exited with code 2 (incomplete / BUDGET_EXCEEDED); refusing to treat partial output as complete." >&2
            exit 2
        elif [ "$rc" -ne 0 ]; then
            exit "$rc"
        fi
    >>>

    output {
        File vcf = "~{prefix}.loligo.vcf.gz"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
