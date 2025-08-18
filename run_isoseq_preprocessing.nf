#! /usr/bin/env nextflow

nextflow.enable.dsl = 2

workflow {
    // Define channels for inputs that are not parameters
    fasta_lib_seqs_ch = Channel.fromPath(params.fasta_lib_seqs)
    mas16primers_ch = Channel.fromPath(params.mas16primers)
    barcodes_ch = Channel.fromPath(params.barcodes)
    ref_mmi_ch = Channel.fromPath(params.ref_mmi)
    genfa_ch = Channel.fromPath(params.genfa)
    bed12_ch = Channel.fromPath(params.bed12)
    gtf_anno_ch = Channel.fromPath(params.gtf_anno)
    pigeon_cage_peak_ch = Channel.fromPath(params.pigeon_cage_peak)
    pigeon_poly_a_ch = Channel.fromPath(params.pigeon_poly_a)
    pigeon_coverage_ch = Channel.fromPath(params.pigeon_coverage)

    // Determine the input for MisER based on starting option
    def miser_input
    if (params.start_from_miser) {
        if (!params.miser_input_bam) {
            error "Parameter 'miser_input_bam' must be specified when 'start_from_miser' is true."
        }
        miser_input = Channel.fromPath(params.miser_input_bam)
        log.info "Starting pipeline from MisER. Using ${params.miser_input_bam} as input for MisER."
    } else {
        // Existing logic for prior steps
        def skera_output_for_lima
        if (!params.skip_skera) {
            hifi_reads_ch = Channel.fromPath(params.hifi_reads)
            skera_split(hifi_reads_ch, mas16primers_ch, params.libid)
            skera_output_for_lima = skera_split.out.skera_bam
        } else {
            if (!params.initial_input_bam) {
                error "Parameter 'initial_input_bam' must be specified when 'skip_skera' is true."
            }
            skera_output_for_lima = Channel.fromPath(params.initial_input_bam)
            log.info "Skipping skera_split. Using ${params.initial_input_bam} as input for Lima."
        }

        lima(skera_output_for_lima, fasta_lib_seqs_ch, params.libid)
        isoseq_tag(lima.out.lima_fl_5p_3p_bam, params.libid)
        isoseq_refine(isoseq_tag.out.isoseq_flt_bam, fasta_lib_seqs_ch, params.libid)
        isoseq_correct(isoseq_refine.out.isoseq_fltnc_bam, barcodes_ch, params.libid)
        samtools_sort(isoseq_correct.out.isoseq_corrected_bam, params.libid)
        isoseq_groupdedup(samtools_sort.out.samtools_sorted_bam, params.libid, params.output_dir)
        isoseq_bcstats(isoseq_correct.out.isoseq_corrected_bam, params.libid, params.output_dir)
        pbmm2_align(isoseq_groupdedup.out.isoseq_dedup_bam, ref_mmi_ch, params.libid)
        miser_input = pbmm2_align.out.pbmm2_mapped_bam // Input for miser comes from pbmm2_align
    }

    // Process 10: MisER (unified input)
    miser(
        miser_input,
        genfa_ch,
        bed12_ch,
        params.libid
    )

    // Process 11: Samtools Modify
    samtools_modify(
        miser.out.miser_corrected_bam,
        params.libid,
        params.output_dir
    )

    // Process 12: Isoseq Collapse (updated to use the modified BAM and new output path)
    isoseq_collapse_modified(
        samtools_modify.out.samtools_modified_bam,
        params.libid,
        params.output_dir
    )

    // Process 13: Pigeon Prepare
    pigeon_prepare(
        isoseq_collapse_modified.out.collapsed_gff,
        params.libid,
        params.output_dir
    )

    // Process 14: Pigeon Classify
    pigeon_classify(
        isoseq_collapse_modified.out.collapsed_abundance_txt,
        pigeon_prepare.out.collapsed_sorted_gff,
        gtf_anno_ch,
        genfa_ch,
        pigeon_cage_peak_ch,
        pigeon_poly_a_ch,
        pigeon_coverage_ch,
        params.libid,
        params.output_dir
    )

    // Process 15: Pigeon Filter
    pigeon_filter(
        pigeon_prepare.out.collapsed_sorted_gff,
        pigeon_classify.out.classification_txt,
        pigeon_classify.out.junctions_txt,
        pigeon_classify.out.summary_txt,
        params.libid,
        params.output_dir
    )

    // Process 16: Pigeon Report
    pigeon_report(
        pigeon_filter.out.filtered_classification_txt,
        params.libid,
        params.output_dir
    )

    // Process 17: Pigeon Make-Seurat
    pigeon_make_seurat(
        isoseq_groupdedup.out.isoseq_dedup_fasta,
        isoseq_collapse_modified.out.collapsed_group_txt,
        pigeon_filter.out.filtered_classification_txt,
        params.libid,
        params.output_dir
    )
}


// --- Existing Processes (potentially with minor updates) ---

process skera_split {
    debug true
    tag "${libid}"
    cpus 4

    input:
        path hifi_reads
        path mas16primers
        val libid

    output:
        path "${libid}.skera.bam", emit: skera_bam
        path "${libid}.log", emit: skera_log

    script:
    """
    skera split -j ${task.cpus} \\
            --log-file ${libid}.log \\
            ${hifi_reads} ${mas16primers} ${libid}.skera.bam
    """
}

process lima {
    debug true
    tag "${libid}"
    cpus 4

    input:
        path skera_bam
        path fasta_lib_seqs
        val libid

    output:
        path "${libid}.fl.5p--3p.bam", emit: lima_fl_5p_3p_bam
        path "${libid}.fl.json", emit: lima_json
        path "${libid}.fl.lima.report", emit: lima_report
        path "${libid}.fl.lima.counts", emit: lima_counts

    script:
    """
    lima ${skera_bam} ${fasta_lib_seqs} ${libid}.fl.bam --isoseq --per-read -j ${task.cpus}
    """
}

process isoseq_tag {
    debug true
    tag "${libid}"
    cpus 4

    input:
        path lima_fl_5p_3p_bam
        val libid

    output:
        path "${libid}_flt.bam", emit: isoseq_flt_bam

    script:
    """
    isoseq tag ${lima_fl_5p_3p_bam} ${libid}_flt.bam --design ${params.design} -j ${task.cpus}
    """
}

process isoseq_refine {
    debug true
    tag "${libid}"
    cpus 4

    input:
        path isoseq_flt_bam
        path fasta_lib_seqs
        val libid

    output:
        path "${libid}_fltnc.bam", emit: isoseq_fltnc_bam

    script:
    """
    isoseq refine ${isoseq_flt_bam} ${fasta_lib_seqs} ${libid}_fltnc.bam --require-polya -j ${task.cpus}
    """
}

process isoseq_correct {
    debug true
    tag "${libid}"
    cpus 4

    input:
        path isoseq_fltnc_bam
        path barcodes
        val libid

    output:
        path "${libid}_corrected.bam", emit: isoseq_corrected_bam
        path "${libid}_isoseq_correct.log", emit: isoseq_correct_log

    script:
    """
    isoseq correct --barcodes ${barcodes} --log-level DEBUG --log-file ${libid}_isoseq_correct.log ${isoseq_fltnc_bam} ${libid}_corrected.bam -j ${task.cpus}
    """
}

process samtools_sort {
    debug true
    tag "${libid}"
    cpus 4

    input:
        path isoseq_corrected_bam
        val libid

    output:
        path "${libid}_corrected.sorted.bam", emit: samtools_sorted_bam

    script:
    """
    samtools sort -t CB -@ ${task.cpus} ${isoseq_corrected_bam} -o ${libid}_corrected.sorted.bam
    """
}

process isoseq_groupdedup {
    debug true
    tag "${libid}"
    cpus 4

    input:
        path samtools_sorted_bam
        val libid
        val output_dir

    output:
        path "${libid}_dedup.bam", emit: isoseq_dedup_bam
        path "${libid}_dedup.fasta", emit: isoseq_dedup_fasta

    publishDir "${output_dir}/dedup", mode: 'copy', overwrite: true
    script:
    """
    isoseq groupdedup ${samtools_sorted_bam} ${libid}_dedup.bam -j ${task.cpus} --keep-non-real-cells --batch-size 5000000
    """
}

process isoseq_bcstats {
    debug true
    tag "${libid}"
    cpus 1

    input:
        path isoseq_corrected_bam
        val libid
        val output_dir

    output:
        path "${libid}_bcstats.json", emit: isoseq_bcstats_json
        path "${libid}_bcstats.tsv", emit: isoseq_bcstats_tsv

    publishDir "${output_dir}/bcstats", mode: 'copy', overwrite: true

    script:
    """
    isoseq bcstats --json ${libid}_bcstats.json -o ${libid}_bcstats.tsv ${isoseq_corrected_bam}
    """
}

process pbmm2_align {
    debug true
    tag "${libid}"
    cpus 8

    input:
        path isoseq_dedup_bam
        path ref_mmi // Changed to ref_mmi as per the parameter name
        val libid

    output:
        path "${libid}_mapped.bam", emit: pbmm2_mapped_bam

    script:
    """
    pbmm2 align --preset ISOSEQ --sort ${ref_mmi} ${isoseq_dedup_bam} ${libid}_mapped.bam -j ${task.cpus}
    """
}

// --- New Processes ---

// Process: MisER
process miser {
    debug true
    tag "${libid}"
    cpus 8 // MisER -c 8 implies 8 threads
    
    input:
        path mapped_bam // This is ${ID}_mapped.bam from pbmm2_align
        path genfa
        path bed12
        val libid

    output:
        path "${libid}_me_corrected.bam", emit: miser_corrected_bam
        path "MisER.log", emit: miser_log

    script:
    """ 
    echo "HOST: \$HOSTNAME"
    echo "Conda env: \$CONDA_PREFIX"
    MisER -c ${task.cpus} --strandSpecific --setTag --outBam ${libid}_me_corrected.bam ${mapped_bam} ${genfa} ${bed12} ${libid}.mapped.cell.miser.regions.out.txt 2> MisER.log
    """
}

// Process: Samtools Modify
process samtools_modify {
    debug true
    tag "${libid}"
    cpus 8 // samtools sort -@ 8

    input:
        path me_corrected_bam // From MisER
        val libid
        val output_dir 

    output:
        path "${libid}_me_corrected_modified.bam", emit: samtools_modified_bam
        path "${libid}_me_corrected_modified.bam.bai", emit: samtools_modified_bam_idx
    
    publishDir "${output_dir}/mapped_corrected", mode: 'copy', overwrite: true

    script:
    """
    samtools index ${me_corrected_bam}

    # Create SAM, modify CIGAR, then sort back to BAM
    samtools view -H ${me_corrected_bam} > ${libid}.sam
    samtools view ${me_corrected_bam} | awk 'BEGIN {{OFS="\\t"}} {{\$6 = gensub("M", "=", "g", \$6); print}}' >> ${libid}.sam
    samtools sort -@ ${task.cpus} -O BAM -o ${libid}_me_corrected_modified.bam ${libid}.sam

    samtools index ${libid}_me_corrected_modified.bam

    rm ${libid}.sam
    """
}

// Process: Isoseq Collapse (updated to use MisER modified BAM and new output directory)
process isoseq_collapse_modified {
    debug true
    tag "${libid}"
    cpus 4 // -j 0 often means all available, but setting a default is safer for resources

    input:
        path samtools_modified_bam // From samtools_modify
        val libid
        val output_dir

    output:
        path "${libid}.collapsed.gff", emit: collapsed_gff
        path "${libid}.collapsed.abundance.txt", emit: collapsed_abundance_txt
        path "${libid}.collapsed.group.txt", emit: collapsed_group_txt // Added for pigeon make-seurat
        path "${libid}_collapse.log", emit: collapse_log

    publishDir "${output_dir}/collapse", mode: 'copy', overwrite: true

    script:
    """
    isoseq collapse -j ${task.cpus} --keep-non-real-cells \\
        --log-file ${libid}_collapse.log \\
        --log-level INFO \\
        ${samtools_modified_bam} \\
        ${libid}.collapsed.gff
    """
}

// Process: Pigeon Prepare
process pigeon_prepare {
    debug true
    tag "${libid}"
    cpus 1 // Pigeon prepare usually single-threaded, check tool docs
    


    input:
        path collapsed_gff // From samtools_modify
        val libid
        val output_dir

    output:
        path "${libid}_pigeon_prepare.log", emit: pigeon_prepare_log
        path "${libid}.collapsed.sorted.gff.pgi", emit: pigeon_prepare_pgi // Pigeon prepare outputs a .pgi file
        path "${libid}.collapsed.sorted.gff", emit: collapsed_sorted_gff // -d output directory
                // Pigeon prepare might create other files, add them here if needed for downstream
        // For example, if it creates a directory for results, capture that.
    
    publishDir "${output_dir}/collapse", mode: 'copy', overwrite: true

    script:
    """
    pigeon prepare --log-file ${libid}_pigeon_prepare.log \\
        --log-level INFO \\
        ${collapsed_gff}
    """
}

// Process: Pigeon Classify
process pigeon_classify {
    debug true
    tag "${libid}"
    cpus 8 // -j 0 often means all available, setting to 8 for example

    input:
        path collapsed_abundance_txt // ${OUTPUTDIR}/collapse/${ID}.collapsed.abundance.txt
        path collapsed_sorted_gff // ${OUTPUTDIR}/collapse/${ID}.collapsed.sorted.gff
        path gtf_anno
        path ref_fa // genome.fa
        path cage_peak
        path poly_a
        path coverage
        val libid
        val output_dir

    output:
        path "${libid}_pigeon_classify.log", emit: pigeon_classify_log
        path "${libid}_pigeon_classify", emit: classify_output_dir // -d output directory
        path "${libid}_pigeon_classify/${libid}_classification.txt", emit: classification_txt // The key output for downstream
        path "${libid}_pigeon_classify/${libid}_junctions.txt" , emit: junctions_txt
        path "${libid}_pigeon_classify/${libid}.summary.txt", emit : summary_txt


    publishDir "${output_dir}/pigeon_classify", mode: 'copy', overwrite: true

    script:
        def gtf_sorted = gtf_anno.baseName + ".sorted.gtf"
        def cage_peak_sorted = cage_peak.baseName + ".sorted.bed"
        def poly_a_sorted = poly_a.baseName + ".sorted.txt"
        def pigeon_coverage_sorted = coverage.baseName + ".sorted.tsv"
    """
    pigeon prepare ${cage_peak} ${poly_a} ${gtf_anno} ${collapsed_sorted_gff} ${ref_fa} ${coverage} --log-file ${libid}_pigeon_prepare.log
    
    pigeon classify -j ${task.cpus} \\
        --log-file ${libid}_pigeon_classify.log \\
        --log-level INFO \\
        -d ${libid}_pigeon_classify \\
        -o ${libid} \\
        --cage-peak ${cage_peak_sorted} \\
        --poly-a ${poly_a_sorted} \\
        --coverage ${pigeon_coverage_sorted} \\
        --flnc "${collapsed_abundance_txt}" \\
        --gene-id \\
        ${collapsed_sorted_gff} \\
        ${gtf_sorted} \\
        ${ref_fa}
    """
}

// Process: Pigeon Filter
process pigeon_filter {
    debug true
    tag "${libid}"
    cpus 4 // -j 0 implies multi-threading

    input:
        path collapsed_sorted_gff // input -i
        path classification_txt // input to filter
        path junctions_txt
        path summary_txt
        val libid
        val output_dir

    output:
        path "${libid}_pigeon_filter.log", emit: pigeon_filter_log
        path "${libid}_classification.filtered_lite_classification.txt", emit: filtered_classification_txt
        path "${libid}_classification.filtered_lite_junctions.txt",  emit: filtered_lite_junctions_txt
        path "${libid}_classification.filtered_lite_reasons.txt", emit: filtered_lite_reasons_txt
        path "${libid}.collapsed.sorted.filtered_lite.gff", emit: filtered_lite_gff

    publishDir "${output_dir}/classify", mode: 'copy', overwrite: true

    script:
    """
    pigeon filter -j ${task.cpus} \\
        --log-file ${libid}_pigeon_filter.log \\
        --log-level INFO \\
        --isoforms ${collapsed_sorted_gff} \\
        ${classification_txt}
    """
}


// Process: Pigeon Report
process pigeon_report {
    debug true
    tag "${libid}"
    cpus 1 // -j 0 for report seems unusual, assuming single-threaded default

    input:
        path filtered_classification_txt // ${OUTPUTDIR}/classify/${ID}_classification.filtered_lite_classification.txt
        val libid
        val output_dir

    output:
        path "${libid}_report.log", emit: pigeon_report_log
        path "${libid}_pigeon_report.txt", emit: pigeon_report_txt

    publishDir "${output_dir}/pigeon_report", mode: 'copy', overwrite: true

    script:
    """
    pigeon report -j ${task.cpus} \\
        --log-file ${libid}_report.log \\
        --log-level INFO \\
        ${filtered_classification_txt} \\
        ${libid}_pigeon_report.txt
    """
}

// Process: Pigeon Make-Seurat
process pigeon_make_seurat {
    debug true
    tag "${libid}"
    cpus 4 // -j 0

    input:
        path dedup_fasta // --dedup
        path collapsed_group_txt // --group
        path filtered_classification_txt // main input
        val libid
        val output_dir

    output:
        path "${libid}_pigeon_makeseurat.log", emit: pigeon_makeseurat_log
        path "${libid}_pigeon", emit: seurat_output_dir // -d output directory

    publishDir "${output_dir}/seurat", mode: 'copy', overwrite: true

    script:
    """
    pigeon make-seurat -j ${task.cpus} \\
        --log-file ${libid}_pigeon_makeseurat.log \\
        --log-level INFO \\
        --dedup ${dedup_fasta} \\
        --group ${collapsed_group_txt} \\
        -o ${libid} \\
        -d ${libid}_pigeon \\
        ${filtered_classification_txt}
    """
}