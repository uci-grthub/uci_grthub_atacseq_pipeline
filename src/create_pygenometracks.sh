#!/bin/bash

module load bedtools2/2.30.0
make_tracks_file --trackFiles \
../output/macs2/A1_CKDL250022092-1A_22WCMYLT4_L5_macs2_treat_pileup.bw \
../output/macs2/A2_CKDL250022093-1A_22WCMYLT4_L5_macs2_treat_pileup.bw \
../output/macs2/A3_CKDL250022094-1A_22WCMYLT4_L5_macs2_treat_pileup.bw \
../output/macs2/A4_CKDL250022095-1A_22WCMYLT4_L5_macs2_treat_pileup.bw \
../output/macs2/B1_CKDL250022096-1A_22WCMYLT4_L5_macs2_treat_pileup.bw \
../output/macs2/B2_CKDL250022097-1A_22WCMYLT4_L5_macs2_treat_pileup.bw \
../output/macs2/B3_CKDL250022098-1A_22WCMYLT4_L5_macs2_treat_pileup.bw \
../output/macs2/B4_CKDL250022099-1A_22WCMYLT4_L5_macs2_treat_pileup.bw \
../data/hg38.knownGene.gtf.gz \
-o tracks.ini

pyGenomeTracks --tracks tracks.ini --BED ../data/genes_of_interest.bed --outFileName output.png --width 20 --fontSize 10 --dpi 200
module unload bedtools2/2.30.0