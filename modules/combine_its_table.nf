process COMBINE_ITS_TABLE {
    tag { 'combine_its' }
    label 'process_low'
    publishDir { "${params.outdir}/ITS/07_abundance" }, mode: 'copy'

    conda 'conda-forge::python=3.10'
    container 'quay.io/biocontainers/python:3.10'

    input:
    path taxonomy_files, stageAs: "taxonomy/*"

    output:
    path "ITS_${params.its_taxonomy_level}_abundance_table.tsv", emit: table

    script:
    """
    set -euo pipefail
    python3 ${projectDir}/bin/combine_taxonomy_tables.py \\
        --inputs taxonomy/*.tsv \\
        --output ITS_${params.its_taxonomy_level}_abundance_table.tsv \\
        --level ${params.its_taxonomy_level}
    """
}
