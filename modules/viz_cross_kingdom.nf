process VIZ_CROSS_KINGDOM {
    tag { 'cross_kingdom' }
    label 'process_medium'
    publishDir { "${params.outdir}/cross_kingdom" }, mode: 'copy'

    conda "${projectDir}/assets/env_r_viz.yml"

    input:
    path r_script
    path emu_raw
    path emu_renamed
    path its_renamed

    output:
    path "figures/**", emit: figures, optional: true
    path "*.log",      emit: log

    script:
    // 16S와 ITS 결과가 둘 다 있어야만 실행됩니다 (bacteriome-mycobiome 상관/Procrustes).
    """
    set -euo pipefail
    mkdir -p figures

    python3 ${projectDir}/bin/patch_r_paths.py \\
        --script ${r_script} \\
        --output patched_cross_kingdom.R \\
        --set EMU_RAW=./${emu_raw} \\
        --set EMU_RENAMED=./${emu_renamed} \\
        --set ITS_PATH=./${its_renamed} \\
        --set OUTPUT_DIR=./figures \\
        --set REPORT_DIR=./figures/matching_report \\
        | tee cross_kingdom_patch.log

    Rscript patched_cross_kingdom.R > cross_kingdom_run.log 2>&1
    """
}
