process IDENTIFY_VGRG_CLUSTERS{
    label 'process_medium'
    tag "$meta.id"

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b8/b8b4efa6c2c522efe4d22e40442633ba856be1fb76c57ef4d4babc354ce0e25f/data'
        : 'community.wave.seqera.io/library/hmmer:3.4--d7d2e4a8148ee73e'}"

    input:
    tuple val(meta), path('*')
    path(hmm1)
    path(hmm2)

    output:
    tuple val(meta), path("${prefix}_T6SS_vgrG_cluster_list.out"), emit: clist

    script:
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    : > ${prefix}_T6SS_vgrG_cluster_list.out

    if [[ -f "${prefix}.gff3" ]]; then
        mv ${prefix}.gff3 ${prefix}.gff
    fi

    : > vgrG.TIGR01646.1.table.out
    : > vgrG.TIGR03361.1.table.out

    if [[ -f "${prefix}.faa" ]]; then
        hmmsearch --tblout vgrG.TIGR01646.1.table.out ${hmm1} ${prefix}.faa > /dev/null
        hmmsearch --tblout vgrG.TIGR03361.1.table.out ${hmm2} ${prefix}.faa > /dev/null
    else
        echo "WARNING: ${prefix}.faa not found; emitting an empty VgrG cluster result." >&2
    fi

    if [[ -f "${prefix}_operons.tsv" && -f "${prefix}.gff" ]]; then
        hits=\$(awk '!/^#/ && NF {print \$1}' vgrG.TIGR*.table.out | sort -u)
        while IFS= read -r vgrGlocus; do
            [[ -z "\$vgrGlocus" ]] && continue
            operon=`awk -F '\\t' -v locus="\$vgrGlocus" '\$1 == locus {print \$2; exit}' ${prefix}_operons.tsv`
            [[ -z "\$operon" ]] && continue
            othergenes=`awk -F '\\t' -v operon="\$operon" '\$2 == operon {print \$1}' ${prefix}_operons.tsv`

            curout=""
            while read curgene; do
                [[ -z "\$curgene" ]] && continue
                found=`awk -F '\\t' -v gene="\$curgene" '\$3 == "CDS" && index(\$9, "ID=" gene) {print \$1 "\\t" \$4 "\\t" \$5 "\\t" \$7 "\\t" \$9}' ${prefix}.gff | sed 's/ID=.*locus_tag=//g;s/;.*product=/\\t/g;s/;.*gene=/\\t/g;s/;.*//g'`
                [[ -z "\$found" ]] && continue
                firstpart=`echo -e "\$found" | cut -f 1-5 -d '	'`
                productpart=`echo -e "\$found" | cut -f 6 -d '	'`
                genepart=`echo -e "\$found" | cut -f 7 -d '	'`
                found="\$firstpart	\$genepart	\$productpart"
                curout="\${curout}\${curgene}	\$found\\n"
            done < <(echo "\$othergenes")

            [[ -z "\$curout" ]] && continue

            echo -e "vgrG-like \$vgrGlocus	\${operon}:"

            strand=`echo -e "\$curout" | head -n 1 | cut -f 5`
            if [[ "\$strand" == "+" ]]; then
                echo -e "\$curout" | head -n-1
            else
                echo -e "\$curout" | head -n-1 | tac
            fi

            echo -e ""
        done <<< "\$hits" >> ${prefix}_T6SS_vgrG_cluster_list.out
    fi

    rm -f vgrG.TIGR01646.1.table.out vgrG.TIGR03361.1.table.out
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}" ?: "stub_VGRG"
    """
    echo $args

    touch ${prefix}_T6SS_vgrG_cluster_list.out
    """
}