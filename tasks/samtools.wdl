version 1.2

import "types.wdl"

task SamtoolsSexCheck {
    input {
        String prefix
        File bam
        File bai
        String assembly
        TaskRuntime runtime_cfg
    }

    Map[String, String] sry_coord_map = {
        "GRCh38": "2786855-2787682",
        "GRCh37": "2654896-2655723"
    }
    String? resolved_sry_coords = if contains_key(sry_coord_map, assembly) then sry_coord_map[assembly] else None

    command <<<
        set -euo pipefail
        sry_coords="~{select_first([resolved_sry_coords, ""])}"
        if [ -z "$sry_coords" ]; then
            echo "Unsupported assembly: ~{assembly}" >&2
            exit 1
        fi

        ln -s "~{bam}" input.bam
        ln -s "~{bai}" input.bam.bai
        chrom=$(samtools idxstats input.bam | awk '$1=="Y" || $1=="chrY" {print $1; exit}')
        if [ -z "$chrom" ]; then
            echo "Chromosome Y/chrY not found in BAM index" >&2
            exit 1
        fi

        samtools view -c input.bam "${chrom}:${sry_coords}" > "~{prefix}.SRY.count.txt"
    >>>

    output {
        File SRY_count = "~{prefix}.SRY.count.txt"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
