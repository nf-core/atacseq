process MULTIQC {
    label 'process_medium'

    conda 'bioconda::multiqc=1.35'
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c8/c8e346f4f6080eadf1253505e6ff09ef004454fc18e8d672006fd7b222cc412e/data'
        : 'community.wave.seqera.io/library/multiqc:1.35--c17fb751507e9dfc'}"

    input:
    path multiqc_files
    path multiqc_config, stageAs: 'config/pipeline/*'
    path extra_multiqc_config, stageAs: 'config/extra/*'
    path multiqc_logo

    path ('fastqc/*')
    path ('trimgalore/fastqc/*')
    path ('trimgalore/*')

    path ('alignment/library/*')
    path ('alignment/library/*')
    path ('alignment/library/*')

    path ('alignment/merged_library/unfiltered/*')
    path ('alignment/merged_library/unfiltered/*')
    path ('alignment/merged_library/unfiltered/*')
    path ('alignment/merged_library/unfiltered/picard_metrics/*')

    path ('alignment/merged_library/filtered/*')
    path ('alignment/merged_library/filtered/*')
    path ('alignment/merged_library/filtered/*')
    path ('alignment/merged_library/filtered/picard_metrics/*')

    path ('preseq/*')

    path ('deeptools/*')
    path ('deeptools/*')

    path ('macs3/merged_library/peaks/*')
    path ('macs3/merged_library/peaks/*')
    path ('macs3/merged_library/annotation/*')
    path ('macs3/merged_library/featurecounts/*')

    path ('alignment/merged_replicate/*')
    path ('alignment/merged_replicate/*')
    path ('alignment/merged_replicate/*')
    path ('alignment/merged_replicate/picard_metrics/*')

    path ('macs3/merged_replicate/peaks/*')
    path ('macs3/merged_replicate/peaks/*')
    path ('macs3/merged_replicate/annotation/*')
    path ('macs3/merged_replicate/featurecounts/*')

    path ('deseq2_library/*')
    path ('deseq2_library/*')
    path ('deseq2_replicate/*')
    path ('deseq2_replicate/*')

    output:
    path "*multiqc_report.html", emit: report
    path "*_data"              , emit: data
    path "*_plots"             , optional:true, emit: plots
    // MultiQC must NOT push its version to the `versions` topic: its own input depends on
    // that topic being resolved, so publishing to it creates a cycle that hangs the run.
    tuple val("${task.process}"), val('multiqc'), eval("multiqc --version | sed -e \"s/multiqc, version //g\""), emit: versions
    when:
    task.ext.when == null || task.ext.when

    script:
    def args         = task.ext.args ?: ''
    def config       = multiqc_config ? "--config ${multiqc_config}" : ''
    def extra_config = extra_multiqc_config ? "--config ${extra_multiqc_config}" : ''
    def logo         = multiqc_logo ? "--cl-config 'custom_logo: \"${multiqc_logo}\"'" : ''
    """
    multiqc \\
        -f \\
        $args \\
        $config \\
        $extra_config \\
        $logo \\
        .

    """

    stub:
    """
    mkdir -p multiqc_data
    touch multiqc_report.html
    touch multiqc_data/multiqc.log
    """
}
