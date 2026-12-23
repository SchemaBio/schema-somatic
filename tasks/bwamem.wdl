version 1.2

import "types.wdl"

task BwaAlign {
    input {
        String prefix
        File read_1
        File read_2
        Directory ref_dir
        String ref_fasta_name
        Boolean preserve_order = false
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, ref_fasta_name)

    command <<<
        set -euo pipefail

        if [ "~{if preserve_order then "true" else "false"}" = "true" ]; then
            # UMI 流程要求比对输出与 unmapped BAM 保持完全一致的 read 顺序，
            # 并使用 -Y 对 supplementary alignments 执行 soft-clipping。
            command -v bwa >/dev/null 2>&1 || { echo "[ERROR] Standard BWA is required when preserve_order=true." >&2; exit 1; }
            for suffix in amb ann bwt pac sa; do
                [ -r "~{ref_fasta}.$suffix" ] && [ -s "~{ref_fasta}.$suffix" ] || \
                    { echo "[ERROR] Standard BWA index .$suffix is missing or empty." >&2; exit 1; }
            done

            echo "[RUNNING] *** bwa mem (order-preserving, -Y) ***"
            bwa mem \
                -t ~{runtime_cfg.cpu} \
                -K 150000000 -Y \
                -R "@RG\tID:~{prefix}\tSM:~{prefix}\tPL:SchemaBio\tPU:Somatic" \
                "~{ref_fasta}" \
                "~{read_1}" "~{read_2}" | \
            samtools view -@ 4 -1 -o "~{prefix}.aligned.bam" -
            exit 0
        fi

        # minibwa 为首选；线程数不决定比对工具，索引、CPU 和内存决定可用性。
        USE_MINIBWA=false
        if command -v minibwa >/dev/null 2>&1 && \
           [ -r "~{ref_fasta}.l2b" ] && [ -s "~{ref_fasta}.l2b" ] && \
           [ -r "~{ref_fasta}.mbw" ] && [ -s "~{ref_fasta}.mbw" ] && \
           grep -q -E "avx2|avx512" /proc/cpuinfo; then
            MEM_KB=$(grep MemTotal /proc/meminfo | awk '{print $2}')
            if [ "$MEM_KB" -gt 16777216 ]; then
                USE_MINIBWA=true
                echo "[INFO] Using preferred minibwa indexes."
            else
                echo "[WARN] Insufficient memory for minibwa ($MEM_KB KB)."
            fi
        fi
        if [ "$USE_MINIBWA" = false ]; then
            echo "[WARN] minibwa is unavailable on this node; checking standard BWA fallback."
            command -v bwa >/dev/null 2>&1 || { echo "[ERROR] Neither minibwa nor standard BWA is usable." >&2; exit 1; }
            for suffix in amb ann bwt pac sa; do
                [ -r "~{ref_fasta}.$suffix" ] && [ -s "~{ref_fasta}.$suffix" ] || \
                    { echo "[ERROR] minibwa is unavailable and standard BWA index .$suffix is missing or empty." >&2; exit 1; }
            done
        fi

        # 注意：无论是谁跑，最终吐出的 BAM 名字必须一样，保证下游无缝衔接
        if [ "$USE_MINIBWA" = true ]; then
            echo "[RUNNING] *** minibwa map ***"
            minibwa map \
                -R "@RG\tID:~{prefix}\tSM:~{prefix}\tPL:SchemaBio\tPU:Somatic" \
                -t ~{runtime_cfg.cpu} \
                "~{ref_fasta}" \
                "~{read_1}" "~{read_2}" | \
            samtools sort -@ 4 -m 2G -o "~{prefix}.sorted.bam" -
        else
            echo "[RUNNING] *** bwa mem ***"
            bwa mem \
                -t ~{runtime_cfg.cpu} \
                -M -R "@RG\tID:~{prefix}\tSM:~{prefix}\tPL:SchemaBio\tPU:Somatic" \
                "~{ref_fasta}" \
                "~{read_1}" "~{read_2}" | \
            samtools sort -@ 4 -m 2G -o "~{prefix}.sorted.bam" -
        fi

        # 统一建索引
        samtools index "~{prefix}.sorted.bam"
    >>>

    output {
        File out_bam = if preserve_order then "~{prefix}.aligned.bam" else "~{prefix}.sorted.bam"
        File? out_bai = if preserve_order then None else "~{prefix}.sorted.bam.bai"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
