process TIGER_TIGER {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/e2/e218e1f97b10be5bf054fc8d8793eb3fe8061a1cac7626a12d7c0cf989765a90/data'
        : 'community.wave.seqera.io/library/aragorn_bedtools_blast_hmmer_pruned:6e079115f3124877'}"

    input:
    tuple val(meta), path(fna), path(gff3), path(faa)
    path(tigerdb)
    path(blastdb)

    output:
    tuple val(meta), path("${prefix}_TIGER2_final.table.out") , emit: table
    tuple val("${task.process}"), val('tiger'), eval("perl tiger_task/TIGER-TIGER2.1/bin/tiger.pl -version 2>&1 | head -n 1"), emit: versions_tiger, topic: versions

    script:
    prefix   = task.ext.prefix ?: "${meta.id}"
    def args = task.ext.args ?: ''
    """
    pfam_source="${tigerdb}/Pfam-A.hmm"
    if [[ ! -f "\$pfam_source" ]]; then
        pfam_source="${tigerdb}/TIGER-TIGER2.1/db/Pfam-A.hmm"
    fi

    if [[ ! -f "\$pfam_source" ]]; then
        echo "Pfam-A.hmm is missing from ${tigerdb}; install the TIGER database before running TIGER." >&2
        exit 1
    fi

    # Give each task a private TIGER tree; the shared database remains read-only.
    mkdir -p tiger_task/TIGER-TIGER2.1
    cp -a "${tigerdb}/TIGER-TIGER2.1/." tiger_task/TIGER-TIGER2.1/
    rm -f tiger_task/TIGER-TIGER2.1/db/Pfam-A.hmm
    ln -s "\$(realpath "\$pfam_source")" tiger_task/TIGER-TIGER2.1/db/Pfam-A.hmm

    if [[ -f "${prefix}.gff" ]]; then
        cp ${prefix}.gff ${prefix}.gff3
    fi

    mkdir -p TIGER2/protein
    cp ${prefix}.fna TIGER2/genome.fa
    cp ${prefix}.faa TIGER2/protein/protein.faa
    # Remove > and < from the gff
    awk 'BEGIN{FS=OFS="\\t"} { gsub(/[<>]/, "", \$4); gsub(/[<>]/, "", \$5); print }' ${prefix}.gff3 > TIGER2/protein/protein.gff

    # move db symlink in
    mv ${blastdb} TIGER2
    cd TIGER2

    ### begin perl scripts

    # Run islander
    perl ../tiger_task/TIGER-TIGER2.1/bin/islander.pl -tax B -cpu ${task.cpus} genome.fa > islander.log 2>&1

    # Run tiger
    perl ../tiger_task/TIGER-TIGER2.1/bin/tiger.pl -db ${blastdb} -fasta genome.fa -cpu ${task.cpus} -outDir ${prefix} ${args} > tiger.log 2>&1

    # Run typing
    perl ../tiger_task/TIGER-TIGER2.1/bin/typing.pl genome.island.nonoverlap.gff > typing.log 2>&1

    # Run resolve
    perl ../tiger_task/TIGER-TIGER2.1/bin/resolve.pl mixed lenient

    # Run final typing
    perl ../tiger_task/TIGER-TIGER2.1/bin/typing.pl resolve3.gff

    echo "Onto parsing output."

    # Parse output
    set +u
    declare -A aatable
    aatable=( ["C"]="Cys" 
            ["D"]="Asp"
            ["S"]="Ser"
            ["Q"]="Gln"
            ["K"]="Lys"
            ["I"]="Ile"
            ["P"]="Pro"
            ["T"]="Thr"
            ["F"]="Phe"
            ["N"]="Asn"
            ["G"]="Gly"
            ["H"]="His"
            ["L"]="Leu"
            ["R"]="Arg"
            ["W"]="Trp"
            ["A"]="Ala"
            ["V"]="Val"
            ["E"]="Glu"
            ["Y"]="Tyr"
            ["M"]="Met" )
            
    cd ..

    # prepare prefix.nofasta.gff3
    awk -F'\t' 'BEGIN{OFS="\t"}
    /^##FASTA/ {exit}           # stop at FASTA section
    !/region\t[0-9]/ && /CDS/ && !/remark/ {print}' \
    ${prefix}.gff3 \
    > ${prefix}.nofasta_pre.gff3
    awk 'BEGIN{FS=OFS="\\t"} { gsub(/[<>]/, "", \$4); gsub(/[<>]/, "", \$5); print }' ${prefix}.nofasta_pre.gff3 > ${prefix}.nofasta.gff3

    touch ${prefix}_TIGER2_final.table.out 
    while read line; do
        replicon=`echo -e "\$line" |  cut -f 1`
        islandtype=`echo -e "\$line" |  cut -f 2`
        startpos=`echo -e "\$line" |  cut -f 4`
        endpos=`echo -e "\$line" |  cut -f 5`
        
        tigerID=`echo -e "\$line" |  cut -f 9 | sed 's/^.*ID=//g;s/;.*//g'`

        target=`echo -e "\$line" |  cut -f 9 | sed 's/;coord=.*//g;s/^.*target=//g'`
        targetlen=`expr length "\$target"`
        if [[ "\$targetlen" == 1 ]]; then
            target="tRNA_\${aatable[\$target]}"
        fi
            if [ \$islandtype == "TIGER" ] || [ \$islandtype == "Islander,TIGER" ]; then
                leftborderseq=`echo -e "\$line" |  cut -f 9 | sed 's/^.*isleLseq=//g;s/;.*//g' | sed 's/[A-Z]//g'`
                rightborderseq=`echo -e "\$line" |  cut -f 9 | sed 's/^.*isleRseq=//g;s/;.*//g' | sed 's/[A-Z]//g'`
                targetseq=`echo -e "\$line" |  cut -f 9 | sed 's/^.*unintSeq=//g;s/;.*//g' | sed 's/[A-Z]//g'`
            fi
        icelength=`echo -e "\$line" |  cut -f 9 | sed 's/^.*;len=//g;s/;.*//g'`
        tandem=`echo -e "\$line" |  cut -f 9 | sed 's/^.*;tandem=//g;s/;.*//g' | sed 's/1,1/no/g;s/\\([0-9]\\),/count=\\1,/g;s/,/,pos=/g'`
        
        #get whether ICE or Phage or PhageICE
        MGEtype=`echo -e "\$line" | cut -f 1-5 | grep -f - ./TIGER2/islesFinal.gff |  cut -f 9 | sed 's/^.*;type=//g;s/;.*//g;s/[0-9]\\+\$//g' | sed 's/other/IME/g'`
        
        #if phage, get phage loci
        if [[ \$MGEtype == *"Phage"*  ]]; then
            phagecomp=`cat ./TIGER2/Isles/\$tigerID/phage.txt | grep -v '#nick' | cut -f 5- | sed 's/\\t/,/g' | sed 's/^,\\+//g;s/,\\+\$//g'`
            phageloci="phage_loci=\$phagecomp;"	
        else
            phageloci=""
        fi

        #get loci for all integrases
        integraseposlist=`echo -e "\$line" |  cut -f 9 | sed 's/^.*;ints=//g;s/;.*//g'`
        curloci=""
        while read intlocus; do
            inttype=`echo -e "\$intlocus" | sed 's/\\..*//g'` 
            intposstart=`echo -e "\$intlocus" | sed 's/^.*://g;s/-.*//g'` 
            intposend=`echo -e "\$intlocus" | sed 's/.*-//g'` 
            intlocus=`echo "\$replicon	\$intposstart	\$intposend" | bedtools intersect -nonamecheck -a stdin -b ./${prefix}.nofasta.gff3 -wb -f 0.90  | grep 'CDS' | grep -v 'remark' | sed 's/^.*locus_tag=//g;s/;.*//g' | tr '\\n' ',' | sed 's/,\$//g'`
            curloci="\$curloci,\$inttype:\$intlocus"
        done < <( echo -e "\$integraseposlist" | tr ',' '\\n' | sort -k2,2g -t : )  
        curloci=`echo -e "\$curloci" | sed 's/^,//g'`
        if [ \$islandtype == "TIGER" ] || [ \$islandtype == "Islander,TIGER" ]; then
                echo -e "\$replicon      \$startpos       \$endpos \$MGEtype;target=\$target;attL=\$leftborderseq;attR=\$rightborderseq;attB=\$targetseq;length=\$icelength;integrase=\$curloci;tandem=\$tandem;\${phageloci}pred_model=\$islandtype" >> ${prefix}_TIGER2_final.table.out
            else
                    echo -e "\$replicon      \$startpos       \$endpos \$MGEtype;target=\$target;length=\$icelength;integrase=\$curloci;tandem=\$tandem;\${phageloci}pred_model=\$islandtype" >> ${prefix}_TIGER2_final.table.out
            fi
    done < ./TIGER2/resolve3.gff

    echo "Printing final table:"
    cat ${prefix}_TIGER2_final.table.out
    """

    stub:
    """
    touch ${prefix}_TIGER2_final.table.out
    """
}
