process DEFENSEFINDER_DEFENSEFINDER {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ee/ee94a112dfef91a559e0dd36a883ada3bce3782b62c12665d369f049c5614d39/data'
        : 'community.wave.seqera.io/library/python_defense-finder_macsyfinder:f0675cd48b82dd0d'}"

    input:
    tuple val(meta), path(faa)
    path(db)

    output:
    tuple val(meta), path("${prefix}_defense_finder_genes.tsv"), emit: tsv, optional: true
    tuple val("${task.process}"), val('defensefinder'), eval("defense-finder version"), topic: versions, emit: versions_defensefinder

    script:
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    export HOME=\$PWD/.defensefinder_home
    mkdir -p "\$HOME"

    export OUTDIR=\$PWD/output

    if defense-finder run --skip-model-version-check --db-type ordered_replicon \\
                       --out-dir \$OUTDIR \\
                       --models-dir ${db} \\
                       ${faa} > defense-finder.log 2>&1; then
        cat defense-finder.log
    else
        status=\$?
        cat defense-finder.log >&2
        if grep -Eqi 'You reach the maximum number of request per hour to github|API rate limit exceeded' defense-finder.log; then
            echo "WARNING: Ignoring DefenseFinder GitHub rate-limit failure for ${meta.id}; no DefenseFinder result will be emitted." >&2
            exit 0
        fi
        exit \$status
    fi

    mv \$OUTDIR/${prefix}_defense_finder_genes.tsv .
    """

    stub:
    prefix   = task.ext.prefix ?: "${meta.id}" ?: "stub_DEFENSEFINDER_DEFENSEFINDER"
    """
    touch ${prefix}_defense_finder_genes.tsv
    """
}