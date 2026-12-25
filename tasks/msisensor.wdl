version 1.2

import "types.wdl"

# MSIsensor-pro v1.3.0 微卫星不稳定性检测（支持 Pair `msi` 与 Tumor-Only `pro` 模式）。
# 优先使用显式 msi_baseline（单样本）/ msi_list，其次自动检索 schema_bundle/<hg19|hg38>.msisensor.list，
# 若均未提供则现场对参考基因组执行 msisensor-pro scan；提供 BED 时自动裁剪位点清单以加速运行。
task MsisensorPro {
    input {
        String prefix
        File tumor_bam
        File tumor_bai
        File? normal_bam
        File? normal_bai
        File? bed
        String fasta
        String assembly
        Directory ref_dir
        Directory? schema_bundle
        File? msi_list
        File? msi_baseline
        Int coverage_threshold = 20
        Float single_threshold = 0.1
        Float msi_high_threshold = 20.0
        Float msi_low_threshold = 10.0
        Int min_sites = 20
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, fasta)
    Map[String, String] assembly_map = {
        "GRCh38": "hg38",
        "GRCh37": "hg19"
    }
    String? resolved_db_prefix = if contains_key(assembly_map, assembly) then assembly_map[assembly] else None
    String db_prefix = select_first([resolved_db_prefix, "unknown"])
    String? bundle_msi_list = if defined(schema_bundle) && db_prefix != "unknown" then join_paths(select_first([schema_bundle]), "~{db_prefix}.msisensor.list") else None
    Boolean is_paired = defined(normal_bam) && defined(normal_bai)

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
        is_paired="~{if is_paired then "true" else "false"}"
        if [ "$is_paired" = "true" ]; then
            link_bam "~{select_first([normal_bam, ""])}" "~{select_first([normal_bai, ""])}" normal.bam
        fi

        # 确定微卫星参考位点列表（或单样本 baseline）
        mode_label="tumor_only"
        use_baseline="false"
        list_src=""
        baseline_file="~{select_first([msi_baseline, ""])}"
        explicit_list="~{select_first([msi_list, ""])}"
        bundle_list="~{select_first([bundle_msi_list, ""])}"

        if [ "$is_paired" = "true" ]; then
            mode_label="pair"
            if [ -n "$explicit_list" ] && [ -f "$explicit_list" ]; then
                list_src="$explicit_list"
            elif [ -n "$bundle_list" ] && [ -f "$bundle_list" ]; then
                list_src="$bundle_list"
            else
                echo "[INFO] No pre-scanned msisensor list found; running msisensor-pro scan on ~{ref_fasta}..." >&2
                msisensor-pro scan -d "~{ref_fasta}" -o scanned.msisensor.list
                list_src="scanned.msisensor.list"
            fi
        else
            if [ -n "$baseline_file" ] && [ -f "$baseline_file" ]; then
                list_src="$baseline_file"
                use_baseline="true"
            elif [ -n "$explicit_list" ] && [ -f "$explicit_list" ]; then
                list_src="$explicit_list"
            elif [ -n "$bundle_list" ] && [ -f "$bundle_list" ]; then
                list_src="$bundle_list"
            else
                echo "[INFO] No pre-scanned msisensor list found; running msisensor-pro scan on ~{ref_fasta}..." >&2
                msisensor-pro scan -d "~{ref_fasta}" -o scanned.msisensor.list
                list_src="scanned.msisensor.list"
            fi
        fi

        # 若提供 BED，先排序合并区间再按二分查找裁剪微卫星清单（保留表头，自动兼容 chr 前缀差异）
        active_list="$list_src"
        bed_file="~{select_first([bed, ""])}"
        if [ -n "$bed_file" ] && [ -f "$bed_file" ]; then
            awk 'BEGIN{FS=OFS="\t"} {
                sub(/\r$/, "")
                if ($0 == "" || $0 ~ /^(#|track|browser)/) next
                if (NF < 3) next
                c = $1; sub(/^chr/, "", c)
                print c, $2 + 0, $3 + 0
            }' "$bed_file" | sort -k1,1 -k2,2n > bed.sorted.tmp

            awk 'BEGIN { FS=OFS="\t" }
            FNR == NR {
                c = $1; st = $2 + 0; en = $3 + 0
                cnt = n[c] + 0
                if (cnt > 0 && st <= e[c, cnt]) {
                    if (en > e[c, cnt]) e[c, cnt] = en
                } else {
                    cnt++
                    n[c] = cnt
                    s[c, cnt] = st
                    e[c, cnt] = en
                }
                next
            }
            FNR == 1 { print; next }
            {
                c = $1; sub(/^chr/, "", c)
                cnt = n[c] + 0
                if (cnt == 0) next
                p = $2 + 0
                lo = 1; hi = cnt; ans = 0
                while (lo <= hi) {
                    mid = int((lo + hi) / 2)
                    if (s[c, mid] <= p) {
                        ans = mid
                        lo = mid + 1
                    } else {
                        hi = mid - 1
                    }
                }
                if (ans > 0 && p <= e[c, ans]) print
            }' bed.sorted.tmp "$list_src" > target.msisensor.list
            rm -f bed.sorted.tmp
            site_lines=$(($(wc -l < target.msisensor.list) - 1))
            if [ "$site_lines" -gt 0 ]; then
                active_list="target.msisensor.list"
                echo "[INFO] Filtered microsatellite list to ${site_lines} sites within BED." >&2
            else
                echo "[WARN] No microsatellite sites overlapped BED; falling back to full list." >&2
            fi
        fi

        if [ "$is_paired" = "true" ]; then
            msisensor-pro msi \
                -d "$active_list" \
                -n normal.bam \
                -t tumor.bam \
                -c ~{coverage_threshold} \
                -b ~{runtime_cfg.cpu} \
                -o "~{prefix}.msi"
        else
            if [ "$use_baseline" = "true" ]; then
                msisensor-pro pro \
                    -d "$active_list" \
                    -t tumor.bam \
                    -c ~{coverage_threshold} \
                    -b ~{runtime_cfg.cpu} \
                    -o "~{prefix}.msi"
            else
                msisensor-pro pro \
                    -d "$active_list" \
                    -i ~{single_threshold} \
                    -t tumor.bam \
                    -c ~{coverage_threshold} \
                    -b ~{runtime_cfg.cpu} \
                    -o "~{prefix}.msi"
            fi
        fi

        cp "~{prefix}.msi" "~{prefix}.msi.tsv"
        if [ -f "~{prefix}.msi_unstable" ]; then
            cp "~{prefix}.msi_unstable" "~{prefix}.msi_unstable.tsv"
        else
            printf "chromosome\tlocation\trepeat_unit_length\trepeat_unit_binary\trepeat_times\tleft_flank_binary\tright_flank_binary\trepeat_unit_bases\tleft_flank_bases\tright_flank_bases\n" > "~{prefix}.msi_unstable.tsv"
        fi

        # 生成结构化 JSON 报告（纯 awk，不依赖容器内 Python）
        awk -v sample="~{prefix}" \
            -v mode="$mode_label" \
            -v use_bl="$use_baseline" \
            -v hi="~{msi_high_threshold}" \
            -v lo="~{msi_low_threshold}" \
            -v min_s="~{min_sites}" \
            'NR==2 {
                total = $1 + 0
                unstable = $2 + 0
                pct = $3 + 0.0
                if (total < min_s) status = "INSUFFICIENT_SITES"
                else if (pct >= hi) status = "MSI-H"
                else if (pct >= lo) status = "MSI-L"
                else status = "MSS"
                printf "{\n"
                printf "  \"sample\": \"%s\",\n", sample
                printf "  \"tool\": \"msisensor-pro\",\n"
                printf "  \"mode\": \"%s\",\n", mode
                printf "  \"used_baseline\": %s,\n", use_bl
                printf "  \"total_sites\": %d,\n", total
                printf "  \"unstable_sites\": %d,\n", unstable
                printf "  \"msi_score_pct\": %.2f,\n", pct
                printf "  \"msi_high_threshold\": %.2f,\n", hi + 0.0
                printf "  \"msi_low_threshold\": %.2f,\n", lo + 0.0
                printf "  \"min_sites\": %d,\n", min_s
                printf "  \"status\": \"%s\"\n", status
                printf "}\n"
            }' "~{prefix}.msi.tsv" > "~{prefix}.msi.json"
    >>>

    output {
        File msi_summary = "~{prefix}.msi.tsv"
        File msi_report = "~{prefix}.msi.json"
        File msi_unstable = "~{prefix}.msi_unstable.tsv"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
