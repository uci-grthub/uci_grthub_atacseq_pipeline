#!/bin/bash

create_report ../data/genes_of_interest.bed \
--genome hg38 \
--exclude-flags 512 \
--tracks \
../output/macs2/A1_CKDL250022092-1A_22WCMYLT4_L5_macs2_treat_pileup.bdg \
../output/macs2/A2_CKDL250022093-1A_22WCMYLT4_L5_macs2_treat_pileup.bdg \
../output/macs2/A3_CKDL250022094-1A_22WCMYLT4_L5_macs2_treat_pileup.bdg \
../output/macs2/A4_CKDL250022095-1A_22WCMYLT4_L5_macs2_treat_pileup.bdg \
../output/macs2/B1_CKDL250022096-1A_22WCMYLT4_L5_macs2_treat_pileup.bdg \
../output/macs2/B2_CKDL250022097-1A_22WCMYLT4_L5_macs2_treat_pileup.bdg \
../output/macs2/B3_CKDL250022098-1A_22WCMYLT4_L5_macs2_treat_pileup.bdg \
../output/macs2/B4_CKDL250022099-1A_22WCMYLT4_L5_macs2_treat_pileup.bdg \
--output ../results/example_bw.html
