version 1.2

import "types.wdl"

# 参考 schema-germline/tasks/vep.wdl，统一使用 ClinVar/cytoBand/GnomAD/Pangolin/EVOScore2/AlphaMissense 及内置插件。
task VEP {
    input {
        String prefix
        File vcf
        Directory cache_dir
        Directory schema_bundle
        String assembly
        String fasta
        String clinvar_version = "20260415"
        Directory ref_dir
        TaskRuntime runtime_cfg
    }

    Map[String, String] assembly_map = {
        "GRCh38": "hg38",
        "GRCh37": "hg19"
    }
    String? resolved_db_prefix = if contains_key(assembly_map, assembly) then assembly_map[assembly] else None
    String db_prefix = select_first([resolved_db_prefix, "unknown"])
    String ref_fasta = join_paths(ref_dir, fasta)
    String clinvar_vcf = join_paths(schema_bundle, "~{db_prefix}_clinvar_~{clinvar_version}.vcf.gz")
    String cytoband_bed = join_paths(schema_bundle, "~{db_prefix}_cytoBand.bed.gz")
    String gnomad_vcf = join_paths(schema_bundle, "~{db_prefix}_gnomad.v4.1.filtered.vcf.gz")
    String pangolin_vcf = join_paths(schema_bundle, "~{db_prefix}_pangolin.vcf.gz")
    String evoscore_vcf = join_paths(schema_bundle, "~{db_prefix}_EVOScore2.vcf.gz")
    String alphamissense_vcf = join_paths(schema_bundle, "~{db_prefix}_AlphaMissense.v3.vcf.gz")

    command <<<
        set -euo pipefail

        if [ "~{db_prefix}" = "unknown" ]; then
            echo "Unsupported assembly: ~{assembly}" >&2
            exit 1
        fi

        cache_str="Uploaded_variation,Location,REF_ALLELE,Allele,Consequence,IMPACT,DOMAINS,Feature,DISTANCE,EXON,INTRON,SYMBOL,STRAND,HGNC_ID,HGVSc,HGVSp,HGVSg,MAX_AF,Protein_position,Amino_acids,Codons,PUBMED,Existing_variation"
        custom_str="cytoBand,ClinVar_CLNSIG,ClinVar_CLNREVSTAT,ClinVar_CLNDN,ClinVar_CLNSTAR"
        gnomad_str="GnomAD_AC_joint,GnomAD_AN_joint,GnomAD_AF_joint,GnomAD_AF_joint_eas,GnomAD_nhomalt_joint_XX,GnomAD_nhomalt_joint_XY"
        pangolin_str="Pangolin_gain_score,Pangolin_loss_score"
        evo_str="EVOScore2_EVOScore"
        am_str="AlphaMissense_AM,AlphaMissense_AMC"
        self_plugin_str="FlankingSequence,MissenseZscore"

        vep \
            --offline --cache \
            --dir_cache "~{cache_dir}" --merged \
            --dir_plugins /opt/vep/.vep/Plugins \
            --force_overwrite --fork ~{runtime_cfg.cpu} \
            -i "~{vcf}" -o "~{prefix}.vep.vcf" \
            --format vcf --vcf \
            --buffer_size 50000 \
            --fa "~{ref_fasta}" \
            --shift_3prime 1 --assembly "~{assembly}" --no_escape --check_existing -exclude_predicted --uploaded_allele --show_ref_allele --numbers --domains \
            --total_length --hgvs --hgvsg --symbol --ccds --uniprot --max_af --pubmed \
            --transcript_filter "stable_id match N[MR]_" \
            --custom "file=~{clinvar_vcf},short_name=ClinVar,format=vcf,type=exact,coords=0,fields=CLNSIG%CLNDN%CLNREVSTAT%CLNSTAR" \
            --custom "file=~{cytoband_bed},short_name=cytoBand,format=bed,type=overlap,coords=0" \
            --custom "file=~{gnomad_vcf},short_name=GnomAD,format=vcf,type=exact,coords=0,fields=AC_joint%AN_joint%AF_joint%AF_joint_eas%nhomalt_joint_XX%nhomalt_joint_XY" \
            --custom "file=~{pangolin_vcf},short_name=Pangolin,format=vcf,type=exact,coords=0,fields=gain_score%loss_score" \
            --custom "file=~{evoscore_vcf},short_name=EVOScore2,format=vcf,type=exact,coords=0,fields=EVOScore" \
            --custom "file=~{alphamissense_vcf},short_name=AlphaMissense,format=vcf,type=exact,coords=0,fields=AM%AMC" \
            --plugin FlankingSequence,10 \
            --plugin MissenseZscoreTranscript,/opt/vep/.vep/Plugins/missenseByTranscript.hg38.v4.1.bed \
            --fields "${cache_str},${custom_str},${gnomad_str},${pangolin_str},${evo_str},${am_str},${self_plugin_str}"
    >>>

    output {
        File out_vcf = "~{prefix}.vep.vcf"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# 针对 SV / 融合断点（Loligo BND 及符号 <DEL>/<DUP>/<INV>/<INS>）的专用 VEP 注释任务。
# 移除了仅适用于 SNV/InDel 的精确匹配库（ClinVar/GnomAD/Pangolin/EVOScore2/AlphaMissense）与插件（FlankingSequence/MissenseZscoreTranscript），
# 保留基因/转录本/外显子/内含子/结构域/MANE/Canonical/重叠比例/最近基因及可选 cytoBand 区间注释。
task VepSV {
    input {
        String prefix
        File vcf
        Directory cache_dir
        Directory? schema_bundle
        String assembly
        String fasta
        Directory ref_dir
        Int max_sv_size = 50000000
        Boolean refseq_only = true
        TaskRuntime runtime_cfg
    }

    Map[String, String] assembly_map = {
        "GRCh38": "hg38",
        "GRCh37": "hg19"
    }
    String? resolved_db_prefix = if contains_key(assembly_map, assembly) then assembly_map[assembly] else None
    String db_prefix = select_first([resolved_db_prefix, "unknown"])
    String ref_fasta = join_paths(ref_dir, fasta)
    String? cytoband_bed = if defined(schema_bundle) then join_paths(select_first([schema_bundle]), "~{db_prefix}_cytoBand.bed.gz") else None

    command <<<
        set -euo pipefail

        if [ "~{db_prefix}" = "unknown" ]; then
            echo "Unsupported assembly: ~{assembly}" >&2
            exit 1
        fi

        has_records="$(gzip -cdfq "~{vcf}" | awk '!/^#/ { c=1 } END { print c+0 }')"
        if [ "$has_records" -eq 0 ]; then
            echo "[INFO] Input SV VCF has no variant records; writing header-only output." >&2
            gzip -cdfq "~{vcf}" > "~{prefix}.sv.vep.vcf"
            exit 0
        fi

        vep_cache_dir="~{cache_dir}"
        rw_cache_tmp=""
        cleanup_rw_cache() {
            if [ -n "$rw_cache_tmp" ] && [ -d "$rw_cache_tmp" ]; then
                rm -rf "$rw_cache_tmp"
            fi
        }
        trap cleanup_rw_cache EXIT

        # --nearest 首次运行需在缓存目录写入 transcript_gene_tss.txt；若缓存只读且索引缺失，
        # 则用软链构建临时可写镜像目录（仅落盘索引文件，不拷贝缓存数据）。
        shopt -s nullglob
        cache_matches=("~{cache_dir}/homo_sapiens_merged/"*"_~{assembly}")
        shopt -u nullglob
        if [ "${#cache_matches[@]}" -eq 1 ]; then
            ver_dir="${cache_matches[0]}"
            tree_file="${ver_dir}/transcript_gene_tss.txt"
            if [ ! -s "$tree_file" ] && [ ! -w "$ver_dir" ]; then
                rw_cache_tmp="$(pwd)/vep_cache_rw"
                rw_ver_dir="${rw_cache_tmp}/homo_sapiens_merged/$(basename "$ver_dir")"
                echo "[INFO] VEP cache is read-only and missing transcript_gene_tss.txt; building temporary writable symlink mirror at $rw_ver_dir" >&2
                mkdir -p "$rw_ver_dir"
                for entry in "$ver_dir"/*; do
                    ln -s "$entry" "$rw_ver_dir/"
                done
                vep_cache_dir="$rw_cache_tmp"
            fi
        fi

        fields="Uploaded_variation,Location,REF_ALLELE,Allele,UPLOADED_ALLELE,Consequence,IMPACT,SYMBOL,HGNC_ID,Feature,Feature_type,BIOTYPE,CANONICAL,MANE_SELECT,STRAND,EXON,INTRON,DOMAINS,DISTANCE,NEAREST,OverlapBP,OverlapPC"

        args=(
            --offline --cache
            --dir_cache "$vep_cache_dir" --merged
            --force_overwrite --no_stats --fork ~{runtime_cfg.cpu}
            -i "~{vcf}" -o "~{prefix}.sv.vep.vcf"
            --format vcf --vcf
            --buffer_size 50000
            --fa "~{ref_fasta}"
            --assembly "~{assembly}"
            --max_sv_size ~{max_sv_size}
            --no_escape
            --exclude_predicted
            --uploaded_allele
            --show_ref_allele
            --symbol
            --biotype
            --canonical
            --mane_select
            --numbers
            --domains
            --overlaps
            --nearest symbol
        )

        if [ "~{if refseq_only then "true" else "false"}" = "true" ]; then
            args+=(--transcript_filter "stable_id match N[MR]_")
        fi

        cytoband_file="~{select_first([cytoband_bed, ""])}"
        if [ -n "$cytoband_file" ]; then
            if [ ! -f "$cytoband_file" ]; then
                echo "[ERROR] cytoBand BED not found: $cytoband_file" >&2
                exit 1
            fi
            args+=(--custom "file=${cytoband_file},short_name=cytoBand,format=bed,type=overlap,coords=0")
            fields="${fields},cytoBand"
        fi

        args+=(--fields "$fields")
        vep "${args[@]}"
    >>>

    output {
        File out_vcf = "~{prefix}.sv.vep.vcf"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
