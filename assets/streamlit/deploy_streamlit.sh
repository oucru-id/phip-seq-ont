#!/usr/bin/env bash
# Serve the PhIP-Seq dashboard.
#
# The port is written in by the pipeline from --streamlit_port; it used to be
# fixed at 8501 regardless of that setting.
#
# Set PHIPSEQ_OFFLINE=1 to stop the app downloading any structure that is not
# already in data/pdb_files.
set -euo pipefail

PORT="__STREAMLIT_PORT__"

cd "$(dirname "${BASH_SOURCE[0]}")"

if ! command -v streamlit > /dev/null 2>&1; then
    echo "streamlit is not installed. Install the requirements first:"
    echo "    pip install -r requirements.txt"
    echo "or run this inside an environment that already has them."
    exit 1
fi

mkdir -p .streamlit
cp -f config.toml .streamlit/

echo "serving on http://localhost:${PORT}"
exec streamlit run streamlit_app.py --server.port="${PORT}"
