process EMU_TO_PICRUST2 {
    tag { 'emu_to_picrust2' }
    label 'process_low'
    publishDir { "${params.outdir}/16S/10_picrust2/input" }, mode: 'copy'

    conda 'conda-forge::python=3.10 conda-forge::pandas conda-forge::biopython'

    input:
    path emu_renamed
    path emu_fasta_db

    output:
    path "emu_otu_table_picrust2.tsv", emit: otu_table
    path "emu_rep_seqs_picrust2.fasta", emit: rep_seqs

    script:
    """
    set -euo pipefail
    python3 ${projectDir}/bin/emu_to_picrust2.py \\
        --emu_table ${emu_renamed} \\
        --emu_fasta_db ${emu_fasta_db} \\
        --out_otu_table emu_otu_table_picrust2.tsv \\
        --out_fasta emu_rep_seqs_picrust2.fasta
    """
}
