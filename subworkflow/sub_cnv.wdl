version 1.2

import "../tasks/types.wdl"
import "../tasks/cnvkit.wdl" as CNVKIT
import "../tasks/cnvanno.wdl" as CNVANNO
import "../tasks/somatic.wdl" as SOMATIC

workflow SubCNV {
    input {
        String prefix
        File tumor_bam
        File tumor_bai
        File? normal_bam
        File? normal_bai
        String? normal_prefix
        File? bed
        File? reference_cnn
        Directory? schema_bundle
        File gene_exon_cnv_script
        String fasta
        String assembly
        Directory ref_dir
        File runtime_config
    }

    Map[String, TaskRuntime] runtime_map = read_json(runtime_config)
    String ref_fasta_name = basename(fasta)
    Boolean is_paired = defined(normal_bam) || defined(normal_bai)
    Boolean use_external_ref = !is_paired && defined(reference_cnn)
    Boolean build_flat_ref = !is_paired && !defined(reference_cnn)
    String resolved_normal_prefix = select_first([normal_prefix, "~{prefix}.normal"])

    TaskRuntime cnvkit_fix_rt = if contains_key(runtime_map, "CNVKitFix") then runtime_map["CNVKitFix"] else runtime_map["CNVKit"]
    TaskRuntime cnvkit_call_rt = if contains_key(runtime_map, "CNVKitCall") then runtime_map["CNVKitCall"] else runtime_map["CNVKit"]

    if (use_external_ref) {
        call CNVKIT.CNVKitExtractBins as ExtractBins {
            reference = select_first([reference_cnn]),
            runtime_cfg = runtime_map["CNVKit"]
        }
    }

    if (!use_external_ref) {
        call CNVKIT.CNVKitAntitarget as PrepareBins {
            prefix = prefix,
            fasta = ref_fasta_name,
            assembly = assembly,
            target_bed = bed,
            schema_bundle = schema_bundle,
            ref_dir = ref_dir,
            runtime_cfg = runtime_map["CNVKit"]
        }
    }

    File active_target_bed = select_first([ExtractBins.target_bed_out, PrepareBins.target_bed_out])
    File active_antitarget_bed = select_first([ExtractBins.antitarget_bed, PrepareBins.antitarget_bed])

    call CNVKIT.CNVKitCoverage as TumorCoverage {
        prefix = prefix,
        target_bed = active_target_bed,
        antitarget_bed = active_antitarget_bed,
        bam = tumor_bam,
        bai = tumor_bai,
        runtime_cfg = runtime_map["CNVKitCoverage"]
    }

    if (is_paired) {
        call CNVKIT.CNVKitCoverage as NormalCoverage {
            prefix = resolved_normal_prefix,
            target_bed = active_target_bed,
            antitarget_bed = active_antitarget_bed,
            bam = select_first([normal_bam]),
            bai = select_first([normal_bai]),
            runtime_cfg = runtime_map["CNVKitCoverage"]
        }

        call CNVKIT.CNVKitReference as NormalReference {
            prefix = resolved_normal_prefix,
            fasta = ref_fasta_name,
            target_coverages = [NormalCoverage.target_coverage],
            antitarget_coverages = [NormalCoverage.antitarget_coverage],
            ref_dir = ref_dir,
            runtime_cfg = runtime_map["CNVKitReference"]
        }
    }

    if (build_flat_ref) {
        call CNVKIT.CNVKitFlatReference as FlatReference {
            prefix = prefix,
            fasta = ref_fasta_name,
            target_bed = active_target_bed,
            antitarget_bed = active_antitarget_bed,
            ref_dir = ref_dir,
            runtime_cfg = runtime_map["CNVKitReference"]
        }
    }

    File active_ref_cnn = select_first([NormalReference.reference, reference_cnn, FlatReference.reference])

    call CNVKIT.CNVKitFix as CNVKitFix {
        prefix = prefix,
        target_coverage = TumorCoverage.target_coverage,
        antitarget_coverage = TumorCoverage.antitarget_coverage,
        reference = active_ref_cnn,
        runtime_cfg = cnvkit_fix_rt
    }

    call CNVKIT.CNVKitCall as CNVKitCall {
        prefix = prefix,
        cnr = CNVKitFix.cnvkit_cnr,
        runtime_cfg = cnvkit_call_rt
    }

    String seg_anno_prefix = "~{prefix}.cnv.segment"
    call CNVANNO.CNVAnno as CNVAnnoSegment {
        prefix = seg_anno_prefix,
        cnv_bed = CNVKitCall.segment_tsv,
        assembly = assembly,
        runtime_cfg = runtime_map["CNVAnno"]
    }

    String bin_anno_prefix = "~{prefix}.cnv.bin"
    call CNVANNO.CNVAnno as CNVAnnoBin {
        prefix = bin_anno_prefix,
        cnv_bed = CNVKitCall.bin_tsv,
        assembly = assembly,
        runtime_cfg = runtime_map["CNVAnno"]
    }

    call SOMATIC.CallGeneExonCnv as CallGeneExonCnv {
        prefix = prefix,
        cnr = CNVKitFix.cnvkit_cnr,
        caller_script = gene_exon_cnv_script,
        schema_bundle = schema_bundle,
        assembly = assembly,
        runtime_cfg = runtime_map["somatic"]
    }

    output {
        File cnv_reference = active_ref_cnn
        File cnv_ratios = CNVKitFix.cnvkit_cnr
        File cnv_segments = CNVKitCall.segments_cns
        File cnv_segment_calls = CNVKitCall.segment_call_cns
        File cnv_bin_calls = CNVKitCall.bin_call_cns
        File cnv_segment_filtered = CNVKitCall.segment_tsv
        File cnv_bin_filtered = CNVKitCall.bin_tsv
        File cnv_segment_anno = CNVAnnoSegment.cnv_anno_result
        File cnv_bin_anno = CNVAnnoBin.cnv_anno_result
        File cnv_gene = CallGeneExonCnv.gene_cnv_tsv
        File cnv_exon = CallGeneExonCnv.exon_cnv_tsv
        File cnv_gene_all = CallGeneExonCnv.gene_cnv_all_tsv
        File cnv_exon_all = CallGeneExonCnv.exon_cnv_all_tsv
        File cnv_gene_exon_json = CallGeneExonCnv.summary_json
    }
}
