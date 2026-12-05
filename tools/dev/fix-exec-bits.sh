#!/usr/bin/env bash
# Mark every tracked script executable, in the working tree and in the index.
#
# The processes invoke these by bare name through Nextflow's staged bin
# directory, so a script without the executable bit fails at run time with
# "Permission denied". Editing a file through a Windows mount drops the bit,
# and `git add` then records mode 644, so this keeps happening. Run it before
# committing, or rely on tests/test_repo_hygiene.py to catch it.
set -euo pipefail

cd "$(git rev-parse --show-toplevel)"

mapfile -t scripts < <(git ls-files bin tools/dev assets | grep -E '\.(py|sh|R|Rscript)$' || true)

if [ ${#scripts[@]} -eq 0 ]; then
    echo "no tracked scripts found"
    exit 0
fi

fixed=0
for script in "${scripts[@]}"; do
    chmod +x "$script"
    mode=$(git ls-files -s "$script" | awk '{print $1}')
    if [ "$mode" != "100755" ]; then
        git update-index --chmod=+x "$script"
        echo "  marked executable: $script"
        fixed=$((fixed + 1))
    fi
done

echo "${#scripts[@]} tracked script(s) checked, $fixed corrected"
