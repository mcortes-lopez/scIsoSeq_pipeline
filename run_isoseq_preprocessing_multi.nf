#! /usr/bin/env nextflow

nextflow.enable.dsl = 2

// Define channels for inputs that are not parameters
fasta_lib_seqs = Channel.fromPath(params.fasta_lib_seqs)
masseq_primers_ch = Channel.value(params.masseq_primers)
barcodes_ch = Channel.fromPath(params.barcodes)
ref_mmi_ch = Channel.fromPath(params.ref_mmi)
genfa_ch = Channel.fromPath(params.genfa)
bed12_ch = Channel.fromPath(params.bed12)
gtf_anno_ch = Channel.fromPath(params.gtf_anno)
pigeon_cage_peak_ch = Channel.fromPath(params.pigeon_cage_peak)
pigeon_poly_a_ch = Channel.fromPath(params.pigeon_poly_a)
pigeon_coverage_ch = Channel.fromPath(params.pigeon_coverage)

workflow {
    def miser_input

    if (params.start_from_miser) {
        if (!params.miser_input_bam) {
            error "Parameter 'miser_input_bam' must be specified when 'start_from_miser' is true."
        }
        miser_input = Channel.fromPath(params.miser_input_bam)
        log.info "Starting pipeline from MisER. Using ${params.miser_input_bam} as input for MisER."
    } else {
        // This is the main branch for processing from scratch
        hifi_reads_ch = Channel.fromPath(params.hifi_reads, checkIfExists: true)
                           .filter { !it.name.endsWith('unassigned.bam') }
        log.info "Filtering out files that end in 'unassigned.bam' and processing each file separately."
        hifi_reads_ch.count().subscribe { count -> println "Number of input files: $count" }
        
        def skera_output_ch
        
        if (!params.skip_skera) {
            paired_inputs_ch = hifi_reads_ch.combine(masseq_primers_ch)
            skera_split(paired_inputs_ch)
            skera_output_ch = skera_split.out.skera_bam
        } else {
            if (!params.initial_input_bam) {
                error "Parameter 'initial_input_bam' must be specified when 'skip_skera' is true."
            }
            initial_input_channel = Channel.fromPath(params.initial_input_bam, checkIfExists: true)
                                         .filter { !it.name.endsWith('undefined.bam') }
            log.info "Skipping skera_split. Using ${params.initial_input_bam} as input for Lima and filtering out 'undefined.bam' files."
            skera_output_ch = initial_input_channel
        }
        // For each skera_output_ch (BAM), run lima with fasta_lib_seqs
        lima_ch = skera_output_ch.map { skera_bam -> tuple(skera_bam, params.fasta_lib_seqs) }
                     .set { lima_input_ch }
        lima(lima_input_ch)
        // Pass only the main BAM output to isoseq_tag
        isoseq_tag(lima.out.lima_fl_5p_3p_bam)
            .map { isoseq_flt_bam -> tuple(isoseq_flt_bam, params.fasta_lib_seqs) }
            | isoseq_refine
        // Pass isoseq_tag output and fasta_lib_seqs to isoseq_refine
        //isoseq_refine(isoseq_tag.out.isoseq_flt_bam, params.fasta_lib_seqs)



        // This is the synchronization point. We explicitly collect the outputs from isoseq_refine
        // and send them as a single list to create_fofn.
        isoseq_refine.out.isoseq_fltnc_bam.collect()
            .set { refined_bams_collected_ch }
        
        create_fofn(refined_bams_collected_ch)
        
        isoseq_correct(create_fofn.out.fofn_ch, barcodes_ch, params.libid)
        samtools_sort(isoseq_correct.out.isoseq_corrected_bam, params.libid)
        isoseq_groupdedup(samtools_sort.out.samtools_sorted_bam, params.libid)
        isoseq_bcstats(isoseq_correct.out.isoseq_corrected_bam, params.libid, params.output_dir)
        pbmm2_align(isoseq_groupdedup.out.isoseq_dedup_bam, ref_mmi_ch, params.libid)

        miser_input = pbmm2_align.out.pbmm2_mapped_bam
    }

    miser(
        miser_input,
        genfa_ch,
        bed12_ch,
        params.libid
    )

    samtools_modify(
        miser.out.miser_corrected_bam,
        params.libid,
        params.output_dir
    )

    isoseq_collapse_modified(
        samtools_modify.out.samtools_modified_bam,
        params.libid,
        params.output_dir
    )

    pigeon_prepare(
        isoseq_collapse_modified.out.collapsed_gff,
        params.libid,
        params.output_dir
    )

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

    pigeon_filter(
        pigeon_prepare.out.collapsed_sorted_gff,
        pigeon_classify.out.classification_txt,
        pigeon_classify.out.junctions_txt,
        pigeon_classify.out.summary_txt,
        params.libid,
        params.output_dir
    )

    pigeon_report(
        pigeon_filter.out.filtered_classification_txt,
        params.libid,
        params.output_dir
    )

    pigeon_make_seurat(
        isoseq_groupdedup.out.isoseq_dedup_fasta,
        isoseq_collapse_modified.out.collapsed_group_txt,
        pigeon_filter.out.filtered_classification_txt,
        params.libid,
        params.output_dir
    )
}

// --- NEW PROCESS TO CREATE FOFN FROM MULTIPLE isoseq_refine OUTPUTS ---
process create_fofn {
    input:
        // Collect all `.fltnc.bam` files from the `isoseq_refine` process
        path bam_files
    output:
        path "${params.libid}.fltnc.fofn", emit: fofn_ch

    script:
        """
        # Create a single File of File Names (FOFN)
        for file in ${bam_files.join(' ')}
        do
            echo \$(realpath "\$file") >> "${params.libid}.fltnc.fofn"
        done
        """
}

// The following processes are now adapted to handle a single file at a time
process skera_split {
    tag "${hifi_reads.baseName}"
    cpus 4

    input:
        tuple path(hifi_reads), path(mas16primers)

    output:
        path "${hifi_reads.baseName}.skera.bam", emit: skera_bam
        path "${hifi_reads.baseName}.log", emit: skera_log

    script:
    """
    skera split -j ${task.cpus} \\
        --log-file ${hifi_reads.baseName}.log \\
        ${hifi_reads} ${mas16primers} ${hifi_reads.baseName}.skera.bam
    """
}


process lima {
    debug true
    tag "${skera_bam.baseName}"
    cpus 4

    input:
        tuple path(skera_bam), path(fasta_lib_seqs)

    output:
        path "${skera_bam.baseName}.fl.5p--3p.bam", emit: lima_fl_5p_3p_bam
        path "${skera_bam.baseName}.fl.json", emit: lima_json
        path "${skera_bam.baseName}.fl.lima.report", emit: lima_report
        path "${skera_bam.baseName}.fl.lima.counts", emit: lima_counts

    script:
    """
    lima ${skera_bam} ${fasta_lib_seqs} ${skera_bam.baseName}.fl.bam --isoseq --per-read -j ${task.cpus}
    """
}

process isoseq_tag {
    debug true
    tag "${lima_fl_5p_3p_bam.baseName}"
    cpus 4

    input:
        path lima_fl_5p_3p_bam

    output:
        path "${lima_fl_5p_3p_bam.baseName}_flt.bam", emit: isoseq_flt_bam

    script:
    """
    isoseq tag ${lima_fl_5p_3p_bam} ${lima_fl_5p_3p_bam.baseName}_flt.bam --design ${params.design} -j ${task.cpus}
    """
}

process isoseq_refine {
    debug true
    tag "${isoseq_flt_bam.baseName}"
    cpus 4

    input:
        tuple path(isoseq_flt_bam), path(fasta_lib_seqs)

    output:
        path "${isoseq_flt_bam.baseName}_fltnc.bam", emit: isoseq_fltnc_bam

    script:
    """
    isoseq refine ${isoseq_flt_bam} ${fasta_lib_seqs} ${isoseq_flt_bam.baseName}_fltnc.bam --require-polya -j ${task.cpus}
    """
}

// isoseq_correct now takes the FOFN file as input
process isoseq_correct {
    debug true
    tag "${libid}"
    cpus 4

    input:
        path isoseq_fltnc_fofn
        path barcodes
        val libid

    output:
        path "${libid}_corrected.bam", emit: isoseq_corrected_bam
        path "${libid}_isoseq_correct.log", emit: isoseq_correct_log

    script:
    """
    isoseq correct --barcodes ${barcodes} --log-level DEBUG --log-file ${libid}_isoseq_correct.log ${isoseq_fltnc_fofn} ${libid}_corrected.bam -j ${task.cpus}
    """
}

// Processes below this point handle the combined data and do not need changes.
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

    output:
        path "${libid}_dedup.bam", emit: isoseq_dedup_bam
        path "${libid}_dedup.fasta", emit: isoseq_dedup_fasta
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
        path ref_mmi
        val libid

    output:
        path "${libid}_mapped.bam", emit: pbmm2_mapped_bam

    script:
    """
    pbmm2 align --preset ISOSEQ --sort ${ref_mmi} ${isoseq_dedup_bam} ${libid}_mapped.bam -j ${task.cpus}
    """
}

// --- New Processes ---

process miser {
    debug true
    tag "${libid}"
    cpus 8
    
    input:
        path mapped_bam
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

process samtools_modify {
    debug true
    tag "${libid}"
    cpus 8

    input:
        path me_corrected_bam
        val libid
        val output_dir 

    output:
        path "${libid}_me_corrected_modified.bam", emit: samtools_modified_bam
        path "${libid}_me_corrected_modified.bam.bai", emit: samtools_modified_bam_idx
    
    publishDir "${output_dir}/mapped_corrected", mode: 'copy', overwrite: true

    script:
    """
    samtools index ${me_corrected_bam}

    samtools view -H ${me_corrected_bam} > ${libid}.sam
    samtools view ${me_corrected_bam} | awk 'BEGIN {{OFS="\\t"}} {{\$6 = gensub("M", "=", "g", \$6); print}}' >> ${libid}.sam
    samtools sort -@ ${task.cpus} -O BAM -o ${libid}_me_corrected_modified.bam ${libid}.sam

    samtools index ${libid}_me_corrected_modified.bam

    rm ${libid}.sam
    """
}

process isoseq_collapse_modified {
    debug true
    tag "${libid}"
    cpus 4

    input:
        path samtools_modified_bam
        val libid
        val output_dir

    output:
        path "${libid}.collapsed.gff", emit: collapsed_gff
        path "${libid}.collapsed.abundance.txt", emit: collapsed_abundance_txt
        path "${libid}.collapsed.group.txt", emit: collapsed_group_txt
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

process pigeon_prepare {
    debug true
    tag "${libid}"
    cpus 1

    input:
        path collapsed_gff
        val libid
        val output_dir

    output:
        path "${libid}_pigeon_prepare.log", emit: pigeon_prepare_log
        path "${libid}.collapsed.sorted.gff.pgi", emit: pigeon_prepare_pgi
        path "${libid}.collapsed.sorted.gff", emit: collapsed_sorted_gff
    
    publishDir "${output_dir}/collapse", mode: 'copy', overwrite: true

    script:
    """
    pigeon prepare --log-file ${libid}_pigeon_prepare.log \\
        --log-level INFO \\
        ${collapsed_gff}
    """
}

process pigeon_classify {
    debug true
    tag "${libid}"
    cpus 8

    input:
        path collapsed_abundance_txt
        path collapsed_sorted_gff
        path gtf_anno
        path ref_fa
        path cage_peak
        path poly_a
        path coverage
        val libid
        val output_dir

    output:
        path "${libid}_pigeon_classify.log", emit: pigeon_classify_log
        path "${libid}_pigeon_classify", emit: classify_output_dir
        path "${libid}_pigeon_classify/${libid}_classification.txt", emit: classification_txt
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

process pigeon_filter {
    debug true
    tag "${libid}"
    cpus 4

    input:
        path collapsed_sorted_gff
        path classification_txt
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

process pigeon_report {
    debug true
    tag "${libid}"
    cpus 1

    input:
        path filtered_classification_txt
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

process pigeon_make_seurat {
    debug true
    tag "${libid}"
    cpus 4

    input:
        path dedup_fasta
        path collapsed_group_txt
        path filtered_classification_txt
        val libid
        val output_dir

    output:
        path "${libid}_pigeon_makeseurat.log", emit: pigeon_makeseurat_log
        path "${libid}_pigeon", emit: seurat_output_dir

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
