process RENAME_SAMPLES {
    tag { "${amplicon}" }
    label 'process_low'
    publishDir { "${params.outdir}/${amplicon}/08_renamed" }, mode: 'copy'

    conda 'conda-forge::python=3.10'
    container 'quay.io/biocontainers/python:3.10'

    input:
    tuple val(amplicon), path(table)
    path samplesheet

    output:
    tuple val(amplicon), path("*_renamed.tsv"), emit: renamed
    path "*_sample_mapping.tsv",                 emit: mapping

    script:
    def stem = table.baseName
    """
    set -euo pipefail
    python3 ${projectDir}/bin/rename_samples.py \\
        --table ${table} \\
        --samplesheet ${samplesheet} \\
        --amplicon ${amplicon} \\
        --output ${stem}_renamed.tsv \\
        --mapping_out ${amplicon}_sample_mapping.tsv \\
        --group_order ${params.group_order}
    """
}
