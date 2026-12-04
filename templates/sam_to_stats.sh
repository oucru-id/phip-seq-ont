#!/bin/bash

: '
Extract alignment summary numbers for the sample annotation table.

Lines are selected by name. The previous version used a positional
"sed 1p;7p;22p;25p;d" over the SN block, which silently selects different
metrics if samtools changes the order or adds a line, and
bin/merge-counts-stats.py turns whatever it finds into column names -- so a
samtools upgrade could have quietly produced a table without the
reads_mapped and raw_total_sequences columns that percent_mapped needs.
'

set -euo pipefail

samtools stats !{sam_file} \
    | grep ^SN \
    | cut -f 2- \
    | grep -E '^(raw total sequences|reads mapped|reads unmapped|average length|maximum length):' \
    > !{sample_id}.stats
