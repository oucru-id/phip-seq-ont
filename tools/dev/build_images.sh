#!/usr/bin/env bash
# Build the phippery image this pipeline needs.
#
# Run this once per machine before `-profile docker`, until the image is
# published to a registry. Everything else the pipeline uses comes from pinned
# BioContainers and is pulled automatically.
set -euo pipefail

TAG="${1:-phip-seq-ont:2.0.0dev}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

echo "building ${TAG} from ${HERE}"
docker build -t "${TAG}" "${HERE}"

echo
echo "built:"
docker image inspect "${TAG}" --format '  {{.RepoTags}}  {{.Size}} bytes'
docker run --rm "${TAG}" python3 -c "import phippery; print('  phippery', phippery.__version__)"
