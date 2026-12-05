process PLOT_VIRUS_SCORE_HEATMAP {
    label 'process_single'

    input:
    path merged

    output:
    path "virus_score_heatmap.html", emit: html
    path "versions.yml",             emit: versions

    script:
    def zmax = params.viz_virus_score_zmax != null ? "--zmax ${params.viz_virus_score_zmax}" : ''
    """
    plot-heatmaps.py virus-scores --scores ${merged} --output virus_score_heatmap.html ${zmax}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        plotly: \$(python3 -c 'import plotly; print(plotly.__version__)')
    END_VERSIONS
    """

    stub:
    """
    echo '<html></html>' > virus_score_heatmap.html
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        plotly: stub
    END_VERSIONS
    """
}
