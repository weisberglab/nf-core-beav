process MACSYFINDER_MODELS{
    label 'process_medium'

    cache true

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/36/3663af6bb6052500138cf4839c085a075a6accdbbd8e98d12ce0096479b6ef0c/data'
        : 'community.wave.seqera.io/library/macsyfinder_biopython_pandas_python_requests:24fd15ebb70bfa28'}"

    input:
    val(signal)

    output:
    path("macsy-finder-models"), emit: db, optional: true
    tuple val("${task.process}"), val('macsyfinder'), eval("macsyfinder --version 2>&1 | head -n 1"), emit: versions_macsyfinder, topic: versions
    tuple val("${task.process}"), val('macsydata'), eval("macsydata --version 2>&1 | head -n 1"), emit: versions_macsydata, topic: versions

    script:
    """
    if macsydata install --target macsy-finder-models TXSScan > macsydata-install.log 2>&1; then
        cat macsydata-install.log
    else
        status=\$?
        cat macsydata-install.log >&2
        if grep -Eqi 'You reach the maximum number of request per hour to github|API rate limit exceeded' macsydata-install.log; then
            echo "WARNING: MacSyFinder model download was rate-limited by GitHub; skipping MacSyFinder for this run." >&2
            rm -rf macsy-finder-models
            exit 0
        fi
        exit \$status
    fi
    """

    stub:
    """
    mkdir macsy-finder-models
    """
}