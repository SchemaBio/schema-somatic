version 1.2

import "types.wdl"

# fgumi UMI 处理模块（替代 fgbio + samtools fastq + GATK MergeBamAlignment/MarkDuplicates）
# UMI 结构示例："5M5S+T" 与 "+T"，其中 M=分子标签，S=跳过碱基，T=模板序列。

task Extract {
    input {
        String prefix
        File read_1
        File read_2
        String read_structure_1
        String read_structure_2
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail

        fgumi extract \
            --inputs "~{read_1}" "~{read_2}" \
            --read-structures "~{read_structure_1}" "~{read_structure_2}" \
            --read-group-id "~{prefix}" \
            --sample "~{prefix}" \
            --library "~{prefix}" \
            --platform "SchemaBio" \
            --platform-unit "Somatic" \
            --threads ~{runtime_cfg.cpu} \
            --max-memory auto \
            --compression-level 1 \
            --output "~{prefix}.unmapped.bam"
    >>>

    output {
        File unmapped_bam = "~{prefix}.unmapped.bam"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

task Fastq {
    input {
        String prefix
        File bam
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail

        fgumi fastq \
            --input "~{bam}" \
            --threads ~{runtime_cfg.cpu} \
            --max-memory auto \
            --out1 "~{prefix}_R1.fastq.gz" \
            --out2 "~{prefix}_R2.fastq.gz" \
            --out0 /dev/null
    >>>

    output {
        File fastq_1 = "~{prefix}_R1.fastq.gz"
        File fastq_2 = "~{prefix}_R2.fastq.gz"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

task ZipperDedup {
    input {
        String prefix
        File unmapped_bam
        File aligned_bam
        String ref_fasta_name
        Directory ref_dir
        String umi_strategy = "adjacency"
        Int umi_edits = 1
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, ref_fasta_name)

    command <<<
        set -euo pipefail
        mkdir -p ./tmp

        zipper_threads=$(( ~{runtime_cfg.cpu} > 1 ? ~{runtime_cfg.cpu} / 2 : 1 ))
        sort_threads=$(( ~{runtime_cfg.cpu} - zipper_threads ))
        if [ "$sort_threads" -lt 1 ]; then
            sort_threads=1
        fi

        # 合并比对结果与 unmapped BAM，恢复 RX/RG 等标签并补全 tc/MC/MQ/ms，
        # 流式输出并按 fgumi dedup 所需的 template-coordinate 顺序排序。
        fgumi zipper \
            --input "~{aligned_bam}" \
            --unmapped "~{unmapped_bam}" \
            --reference "~{ref_fasta}" \
            --threads "$zipper_threads" \
            --output - \
        | fgumi sort \
            --input /dev/stdin \
            --output "./tmp/~{prefix}.tc.bam" \
            --order template-coordinate \
            --tmp-dirs ./tmp \
            --threads "$sort_threads" \
            --max-memory auto \
            --compression-level 1

        # UMI 感知去重；保留全未比对模板（--include-unmapped）以避免改变 QC 总 reads 口径。
        fgumi dedup \
            --input "./tmp/~{prefix}.tc.bam" \
            --output "./tmp/~{prefix}.dedup.tc.bam" \
            --metrics "~{prefix}.fgumi.dedup.metrics.txt" \
            --sample "~{prefix}" \
            --strategy "~{umi_strategy}" \
            --edits ~{umi_edits} \
            --include-unmapped \
            --threads ~{runtime_cfg.cpu} \
            --max-memory auto \
            --compression-level 1

        rm -f "./tmp/~{prefix}.tc.bam"

        # 转为 coordinate 排序并生成 .bam.bai 供下游 PreQC/Mutect2/CNVKit/MSI 使用。
        fgumi sort \
            --input "./tmp/~{prefix}.dedup.tc.bam" \
            --output "~{prefix}.markdup.bam" \
            --order coordinate \
            --write-index \
            --tmp-dirs ./tmp \
            --threads ~{runtime_cfg.cpu} \
            --max-memory auto \
            --compression-level 1

        rm -rf ./tmp
    >>>

    output {
        File markdup_bam = "~{prefix}.markdup.bam"
        File markdup_bai = "~{prefix}.markdup.bam.bai"
        File dedup_metrics = "~{prefix}.fgumi.dedup.metrics.txt"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
