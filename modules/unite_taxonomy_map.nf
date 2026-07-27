process UNITE_TAXONOMY_MAP {
    tag { 'unite_tax_map' }
    label 'process_low'
    publishDir { "${params.outdir}/ITS/ref_cache" }, mode: 'copy'

    conda 'conda-forge::python=3.10'
    container 'quay.io/biocontainers/python:3.10'

    input:
    path unite_fasta

    output:
    path "unite_taxonomy_map.tsv", emit: tax_map

    script:
    """
    set -euo pipefail
    python3 ${projectDir}/bin/build_unite_taxonomy_map.py \\
        --fasta ${unite_fasta} \\
        --output unite_taxonomy_map.tsv
    """
}
