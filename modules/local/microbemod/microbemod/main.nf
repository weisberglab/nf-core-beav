process MICROBEMOD {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0beae4f638723b34be6cc88992f568bee9146153963482c3ed5d3c607836f6da/data':
        'community.wave.seqera.io/library/blast_cath-tools_hmmer_prodigal_pruned:0cdaff76d13cf723' }"

    input:
    tuple val(meta), path(gbff)
    path(db)

    output:
    tuple val(meta), path("${prefix}_mm_out/${prefix}.rm.genes.tsv"), emit: microbeout
    tuple val("${task.process}"), val('MicrobeMod'), eval("${db}/bin/MicrobeMod --version"), topic: versions, emit: versions_microbemod

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    export PATH="./MicrobeMod/.python_packages/bin:\$PATH"
    export PYTHONPATH="./MicrobeMod/.python_packages"
    echo \$PATH

    # skip gene calling by doing -g for genbank instead of -f for fasta
    python "${db}/bin/MicrobeMod" annotate_rm -g "${gbff}" -d "${prefix}_mm_out" -t ${task.cpus} ${args}
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo $args
    
    mkdir ${prefix}_out/
    """
}
