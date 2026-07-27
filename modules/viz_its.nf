process VIZ_ITS {
    tag { "ITS/${script_name}" }
    label 'process_low'
    publishDir { "${params.outdir}/ITS/09_figures" }, mode: 'copy'

    conda "${projectDir}/assets/env_r_viz.yml"

    input:
    tuple val(script_name), path(r_script)
    path its_renamed

    output:
    path "figures/**", emit: figures, optional: true
    path "*.log",      emit: log

    script:
    """
    set -euo pipefail
    mkdir -p figures

    python3 ${projectDir}/bin/patch_r_paths.py \\
        --script ${r_script} \\
        --output patched_${script_name}.R \\
        --set TABLE_PATH=./${its_renamed} \\
        --set OUTPUT_DIR=./figures \\
        --set BASE_DIR=. \\
        | tee ${script_name}_patch.log

    Rscript patched_${script_name}.R > ${script_name}_run.log 2>&1
    """
}
