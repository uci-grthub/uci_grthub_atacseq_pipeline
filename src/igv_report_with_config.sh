#!/bin/bash


# Find all bigwig files in output/macs2
bigwig_dir="/dfs9/ucightf-lab/kstachel/atacseq_proj/output/macs2"
bigwig_files=("$bigwig_dir"/*_macs2_treat_pileup.bw)

# Create a config file for bigwig tracks
bigwig_config="bigwig_config.json"
echo "[" > "$bigwig_config"
for bw in "${bigwig_files[@]}"; do
    sample=$(basename "$bw" | sed 's/_macs2_treat_pileup.bw//')
    echo "  {\"name\": \"$sample\", \"type\": \"bigwig\", \"file\": \"$bw\"}," >> "$bigwig_config"
done
# Remove last comma and close JSON array
sed -i '$ s/},/}/' "$bigwig_config"
echo "]" >> "$bigwig_config"

# Run create_report with bigwig config
create_report ../data/genes_of_interest.bed \
    --genome hg38 \
    --track-config "$bigwig_config" \
    --flanking 5000 \
    --output ../results/example_bw.html

# --output "${output_filename}" \
# --tracks ../data/genes_of_interest.bed \
# --track-config "$bigwig_config" \