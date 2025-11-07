#!/bin/bash

INPUT_PATH=$1

if [ ! -f concat_pelican_results ]; then
    cat "${INPUT_PATH}"*/all_sites.tsv | awk '$4 > 1 || $6 < 1' | sort -k6 > "concat_pelican_results"
fi
