process ASSIGN_TAXONOMY {
    tag { "${meta.id}" }
    label 'process_low'
    publishDir { "${params.outdir}/ITS/06_taxonomy" }, mode: 'copy'

    conda 'conda-forge::python=3.10'
    container 'quay.io/biocontainers/python:3.10'

    input:
    tuple val(meta), path(paf)
    path tax_map

    output:
    tuple val(meta), path("${meta.id}_${params.its_taxonomy_level}.tsv"), emit: taxonomy

    script:
    """
    set -euo pipefail
    python3 ${projectDir}/bin/assign_genus_abundance.py \\
        --paf ${paf} \\
        --tax_map ${tax_map} \\
        --sample ${meta.id} \\
        --output ${meta.id}_${params.its_taxonomy_level}.tsv \\
        --level ${params.its_taxonomy_level} \\
        --min_aln_len ${params.its_min_aln_len} \\
        --min_mapq ${params.its_min_mapq} \\
        --min_identity ${params.its_min_identity}
    """
}
