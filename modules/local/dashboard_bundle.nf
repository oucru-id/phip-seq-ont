process DASHBOARD_BUNDLE {
    label 'process_single'

    input:
    path epitope_data
    path structure_dir
    path assets

    output:
    path "streamlit_app.py",      emit: app
    path "requirements.txt",      emit: requirements
    path "config.toml",           emit: config
    path "deploy_streamlit.sh",   emit: deploy_script
    path "README_streamlit.md",   emit: readme
    path "data",                  emit: data
    path "versions.yml",          emit: versions

    script:
    // Assembles the dashboard from assets/streamlit. The application used to
    // live inside this process as an escaped Python string.
    """
    dashboard-bundle.py --assets ${assets} --epitope-data ${epitope_data} --structure-dir ${structure_dir} --port ${params.streamlit_port} --output-dir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p data
    cp ${assets}/app.py streamlit_app.py
    cp ${assets}/requirements.txt requirements.txt
    cp ${assets}/config.toml config.toml
    cp ${assets}/README.md README_streamlit.md
    sed 's@__STREAMLIT_PORT__@${params.streamlit_port}@' ${assets}/deploy_streamlit.sh > deploy_streamlit.sh
    cp ${epitope_data} data/
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
