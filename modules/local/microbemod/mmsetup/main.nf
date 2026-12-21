process MMSETUP {
    tag 'setup'
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/4b/4bf68bee4b1a24461d122718774c03b13509946e8119b8b28e07d25f5174a292/data':
        'community.wave.seqera.io/library/biopython_git_numpy_pandas_pruned:a3928681787cab6c' }"

    output:
    path "MicrobeMod/", emit: repo
    tuple val("${task.process}"), val('git'), eval("git --version"), topic: versions, emit: versions_git

    script:
    def args = task.ext.args ?: ''
    """
    echo $args

    # Install
    git clone --branch v1.5.1 https://github.com/cultivarium/MicrobeMod.git
    cd MicrobeMod/MicrobeMod/

    # Download DBs
    python download_db.py
    cd ..

    export PIP_CACHE_DIR="\$PWD/.cache/pip"
    export PYTHON_PACKAGES="\$PWD/.python_packages"
    mkdir -p \$PIP_CACHE_DIR \$PYTHON_PACKAGES

    # Build
    python -m pip install --target "\$PYTHON_PACKAGES" --no-build-isolation --cache-dir "\$PIP_CACHE_DIR" .
    cd ..
    """

    stub:
    def args = task.ext.args ?: ''
    """
    echo $args

    mkdir MicrobeMod
    """
}
