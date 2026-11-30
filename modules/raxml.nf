process IQTREE {
    tag "iqtree_phylogeny"
    label 'process_maximum'
    container 'mordziarz/fungi_pipeline:latest'
    publishDir "${params.outdir}/iqtree", mode: 'copy'

    input:
    path(alignment)

    output:
    path("iqtree_out/*"), emit: results

    script:
    """
    set -euo pipefail
    mkdir -p iqtree_out

    echo "Running IQ-TREE using ${task.cpus} cores on file: ${alignment}..."

    iqtree \
        -s ${alignment} \
        -m LG+G4 \
        -bb 1000 \
        -nt ${task.cpus} \
        -o ${params.outgroup} \
        -pre iqtree_out/species_tree
    """
}
