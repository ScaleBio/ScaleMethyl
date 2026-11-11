#!/usr/bin/env python
"""
Generate bed file with genomic windows
"""
import argparse
from pathlib import Path


def parse_args():
    """
    Parse command line arguments
    """
    parser = argparse.ArgumentParser(description="Create BED file with genomic windows")
    parser.add_argument("--genomeTiles", type=int, required=True, help="Size of the windows")
    parser.add_argument("--chromSizes", type=Path, required=True, help="Path to the chrom.sizes file")
    parser.add_argument("--blacklist", type=Path, required=False, help="Path to the blacklist file")
    parser.add_argument("--output", type=Path, required=True, help="Path to the output BED file")
    parser.add_argument(
        "--minimumWindowSize",
        type=int,
        required=False,
        default=1,
        help="Minimum size of the windows",
    )
    return parser.parse_args()


def create_windows(
    chrom_sizes_file: Path,
    blacklist: Path,
    window_size: int,
    output_file: Path,
    minimum_window_size: int = 1,
):
    """
    Create a BED file with genomic windows from a window size and a chrom.sizes file

    Args:
        chrom_sizes_file: path to the chrom.sizes file
        blacklist: path to the blacklist file
        window_size: size of the windows
        output_file: path to the output BED file
    """
    # Read blacklist regions, then sort and merge overlapping regions per chromosome
    blacklist_regions = {}
    if blacklist:
        with open(blacklist, "r") as bl:
            for line in bl:
                fields = line.split()
                if len(fields) < 3:
                    continue  # skip blank lines
                blacklist_regions.setdefault(fields[0], []).append((int(fields[1]), int(fields[2])))
    for chrom, regions in blacklist_regions.items():
        merged = []
        for bl_start, bl_end in sorted(regions):
            if merged and bl_start <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], bl_end))
            else:
                merged.append((bl_start, bl_end))
        blacklist_regions[chrom] = merged

    # Create windows using the chrom.sizes file
    with open(chrom_sizes_file, "r") as f, open(output_file, "w") as out:
        # for each chromosome, create windows of size window_size starting at 0
        for line in f:
            if not line.strip():
                continue
            chrom, size = line.split()[:2]
            size = int(size)
            regions = blacklist_regions.get(chrom, [])
            # index of the first blacklist region that could overlap the current window (regions and windows are both sorted)
            first = 0
            for start in range(0, size, window_size):
                end = min(start + window_size, size)
                while first < len(regions) and regions[first][1] <= start:
                    first += 1
                # write the parts of the window that are not blacklisted
                cursor = start
                for bl_start, bl_end in regions[first:]:
                    if bl_start >= end:
                        break
                    if bl_start > cursor and bl_start - cursor >= minimum_window_size:
                        out.write(f"{chrom}\t{cursor}\t{bl_start}\n")
                    cursor = max(cursor, bl_end)
                if cursor < end and end - cursor >= minimum_window_size:
                    out.write(f"{chrom}\t{cursor}\t{end}\n")


def main():
    args = parse_args()
    create_windows(
        args.chromSizes,
        args.blacklist,
        args.genomeTiles,
        args.output,
        args.minimumWindowSize,
    )


if __name__ == "__main__":
    main()
