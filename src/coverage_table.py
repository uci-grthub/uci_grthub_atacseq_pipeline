import argparse
import pandas as pd
import numpy as np

def read_bedgraph(bedgraph_file):
    # Columns: chrom, start, end, coverage
    df = pd.read_csv(bedgraph_file, sep='\t', header=None, names=['chrom', 'start', 'end', 'coverage'])
    df['start'] = df['start'].astype(int)
    df['end'] = df['end'].astype(int)
    df['coverage'] = df['coverage'].astype(float)
    return df

def read_bed(bed_file):
    # Try reading 4 columns (with name), else fallback to 3 columns and add default names
    try:
        df = pd.read_csv(bed_file, sep='\t', header=None, names=['chrom', 'start', 'end', 'name'], usecols=range(4), dtype=str)
        # Convert start and end to int after reading as strings
        df['start'] = df['start'].astype(int)
        df['end'] = df['end'].astype(int)
    except (pd.errors.ParserError, ValueError):
        df = pd.read_csv(bed_file, sep='\t', header=None, names=['chrom', 'start', 'end'], usecols=range(3), dtype=str)
        df['start'] = df['start'].astype(int)
        df['end'] = df['end'].astype(int)
        df['name'] = [f"region_{i+1}" for i in range(len(df))]
    return df

def compute_coverage(regions, bedgraph):
    """Compute coverage for regions using vectorized operations for efficiency."""
    results = []
    
    # Group bedgraph by chromosome for faster filtering
    bedgraph_by_chrom = {chrom: group.reset_index(drop=True) 
                         for chrom, group in bedgraph.groupby('chrom')}
    
    for idx, region in regions.iterrows():
        region_len = region['end'] - region['start']
        if region_len <= 0:
            results.append({
                'region': region['name'],
                'chrom': region['chrom'],
                'start': region['start'],
                'end': region['end'],
                'average_coverage': 0.0,
                'total_coverage': 0.0
            })
            continue
        
        # Get bedgraph entries for this chromosome
        if region['chrom'] not in bedgraph_by_chrom:
            results.append({
                'region': region['name'],
                'chrom': region['chrom'],
                'start': region['start'],
                'end': region['end'],
                'average_coverage': 0.0,
                'total_coverage': 0.0
            })
            continue
        
        bg_chrom = bedgraph_by_chrom[region['chrom']]
        
        # Vectorized overlap detection: bedgraph.end > region.start AND bedgraph.start < region.end
        overlaps = bg_chrom[
            (bg_chrom['end'] > region['start']) &
            (bg_chrom['start'] < region['end'])
        ]
        
        if len(overlaps) == 0:
            results.append({
                'region': region['name'],
                'chrom': region['chrom'],
                'start': region['start'],
                'end': region['end'],
                'average_coverage': 0.0,
                'total_coverage': 0.0
            })
            continue
        
        # Vectorized calculation of overlap lengths and weighted coverage
        overlap_starts = np.maximum(overlaps['start'].values, region['start'])
        overlap_ends = np.minimum(overlaps['end'].values, region['end'])
        overlap_lens = overlap_ends - overlap_starts
        
        total_cov = np.sum(overlap_lens * overlaps['coverage'].values)
        total_len = np.sum(overlap_lens)
        avg_cov = total_cov / region_len if region_len > 0 else 0.0
        
        results.append({
            'region': region['name'],
            'chrom': region['chrom'],
            'start': region['start'],
            'end': region['end'],
            'average_coverage': avg_cov,
            'total_coverage': total_cov
        })
    
    return pd.DataFrame(results)

def main():
    parser = argparse.ArgumentParser(description="Compute coverage table for regions from bedGraph.")
    parser.add_argument('--bedgraph', required=True, help='Input bedGraph file (from bedtools genomecov)')
    parser.add_argument('--regions', required=True, help='BED file with regions of interest')
    parser.add_argument('--output', required=True, help='Output TSV file')
    args = parser.parse_args()

    bedgraph = read_bedgraph(args.bedgraph)
    regions = read_bed(args.regions)
    table = compute_coverage(regions, bedgraph)
    table.to_csv(args.output, sep='\t', index=False)

if __name__ == "__main__":
    main()