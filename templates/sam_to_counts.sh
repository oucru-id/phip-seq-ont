#!/bin/bash

: '
Turn the SAM file into per-reference counts.

Reads are filtered on SAM flags rather than on MAPQ: about half of the VIR3
library consists of peptides whose oligo inserts are identical, so a read from
one of those has no unique best alignment and therefore a low MAPQ by
definition. Filtering on MAPQ would discard a large part of the library.
Duplicate inserts are pooled later instead, by bin/replicate-counts.py.

0x904 = unmapped (0x4) + secondary (0x100) + supplementary (0x800).
'

set -euo pipefail
CPUS=!{task.cpus}

samtools view -u -F 0x904 -@ ${CPUS} !{sam_file} \
    | samtools sort -@ ${CPUS} -o !{sample_id}.bam -

samtools index -b !{sample_id}.bam

samtools idxstats !{sample_id}.bam \
    | cut -f 1,3 \
    | sed "/^*/d" > !{sample_id}.counts
