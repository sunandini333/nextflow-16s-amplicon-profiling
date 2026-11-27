#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

params.reads_dir     = "${projectDir}/raw_reads"
params.dada2_train   = "${projectDir}/db/rdp_train_set_18.fa.gz"
params.dada2_species = "${projectDir}/db/rdp_species_assignment_18.fa.gz"
params.trunc_f       = 140
params.trunc_r       = 140
params.threads       = 4
params.outdir        = "${projectDir}/results"

process RUN_DADA2 {
    cpus params.threads
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path reads_dir
    path train_fa
    path species_fa

    output:
    path "species_abundance_matrix.csv"
    path "asv_counts_matrix.csv"
    path "asv_taxonomy_table.csv"
    path "dada2_read_tracking.csv"

    script:
    """
    run_dada2.R \\
        ${reads_dir} \\
        ${train_fa} \\
        ${species_fa} \\
        ${task.cpus} \\
        ${params.trunc_f} \\
        ${params.trunc_r}
    """
}

workflow {
    reads_ch   = Channel.value(file(params.reads_dir, checkIfExists: true))
    train_ch   = Channel.value(file(params.dada2_train, checkIfExists: true))
    species_ch = Channel.value(file(params.dada2_species, checkIfExists: true))

    RUN_DADA2(reads_ch, train_ch, species_ch)
}
