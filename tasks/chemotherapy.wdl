version 1.2

import "types.wdl"

# 基于 BAM 对 data/chemotherapy_sites.tsv 中的胚系药物基因组位点定点分型（固定输出目录中全部位点，未覆盖/低深度标为 NA）
task ChemotherapySites {
    input {
        String prefix
        String role
        File bam
        File bai
        Directory ref_dir
        String fasta
        String assembly
        File script
        File catalog
        Int min_depth = 20
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, fasta)

    command <<<
        set -euo pipefail

        case "~{bai}" in
            *.csi) bai_ext=".csi" ;;
            *) bai_ext=".bai" ;;
        esac
        ln -s "~{bam}" input.bam
        ln -s "~{bai}" "input.bam${bai_ext}"

        python3 "~{script}" \
            --sample "~{prefix}" \
            --role "~{role}" \
            --bam input.bam \
            --assembly "~{assembly}" \
            --fasta "~{ref_fasta}" \
            --catalog "~{catalog}" \
            --min-depth ~{min_depth} \
            --output "~{prefix}.chemotherapy.tsv"
    >>>

    output {
        File report = "~{prefix}.chemotherapy.tsv"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
