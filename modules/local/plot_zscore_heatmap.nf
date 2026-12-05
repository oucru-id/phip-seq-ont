process PLOT_ZSCORE_HEATMAP {
    label 'process_single'

    input:
    path zscore
    path peptide_table

    output:
    path "zscore_heatmap.html", emit: html
    path "versions.yml",        emit: versions

    script:
    // Peptides are joined to the z-scores by id and samples are read from the
    // matrix; the previous version assumed both were in row order.
    def zmax    = params.viz_zscore_zmax != null ? "--zmax ${params.viz_zscore_zmax}" : ''
    def caption = params.viz_caption ? "--caption '${params.viz_caption}'" : ''
    """
    plot-heatmaps.py zscores --zscore ${zscore} --peptide-table ${peptide_table} --group-column ${params.peptide_org_col} --output zscore_heatmap.html ${zmax} ${caption}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        plotly: \$(python3 -c 'import plotly; print(plotly.__version__)')
    END_VERSIONS
    """

    stub:
    """
    echo '<html></html>' > zscore_heatmap.html
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        plotly: stub
    END_VERSIONS
    """
}
