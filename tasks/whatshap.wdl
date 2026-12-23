version 1.2

import "types.wdl"

task Whatshap {
    input {
        String prefix
        File bam
        File bai
        File vcf
        File vcf_tbi
        String fasta
        Directory ref_dir
        String? sample_name
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, fasta)

    command <<<
        set -euo pipefail

        ln -s "~{bam}" input.bam
        ln -s "~{bai}" input.bam.bai
        ln -s "~{vcf}" input.vcf.gz
        ln -s "~{vcf_tbi}" input.vcf.gz.tbi

        # 空染色体分片直接透传，避免无 reads/无变异时 whatshap 报错或空耗启动开销。
        if [ -z "$(bcftools view -H input.vcf.gz | head -n 1)" ]; then
            cp input.vcf.gz "~{prefix}.phase.vcf.gz"
            cp input.vcf.gz.tbi "~{prefix}.phase.vcf.gz.tbi"
            exit 0
        fi

        # 配对 VCF 同时包含 NORMAL 和 TUMOR 时，仅对 tumor 样本使用 tumor BAM 定相。
        target_sample="~{select_first([sample_name, ""])}"
        if [ -z "$target_sample" ]; then
            target_sample=$(bcftools view -h input.vcf.gz | awk -F= '/^##tumor_sample=/ {print $2; exit}' || true)
        fi

        sample_args=()
        if [ -n "$target_sample" ]; then
            sample_args=(--sample "$target_sample")
        fi

        whatshap phase \
            --reference="~{ref_fasta}" \
            "${sample_args[@]}" \
            -o "~{prefix}.phase.vcf" \
            input.vcf.gz \
            input.bam

        bgzip -f "~{prefix}.phase.vcf"
        tabix -f -p vcf "~{prefix}.phase.vcf.gz"
    >>>

    output {
        File out_vcf = "~{prefix}.phase.vcf.gz"
        File out_vcf_tbi = "~{prefix}.phase.vcf.gz.tbi"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
