#!/usr/bin/env python3

import os

def merge_files(file1, file2, output_file):
    """
    Merge two files by the first column, taking the maximum value from both files for each key.
    """
    # Read first file
    data = {}
    with open(file1, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) >= 2:
                key = parts[0]
                try:
                    value = float(parts[1])
                    data[key] = value
                except ValueError:
                    continue
    
    # Read second file and update with maximum values
    with open(file2, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) >= 2:
                key = parts[0]
                try:
                    value = float(parts[1])
                    if key in data:
                        if value > data[key]:
                            data[key] = value
                    else:
                        data[key] = value
                except ValueError:
                    continue
    
    # Write merged data to output file
    with open(output_file, 'w') as f:
        for key, value in sorted(data.items()):
            f.write(f"{key}\t{value}\n")


if __name__ == "__main__":
    import sys
    if len(sys.argv) != 4:
        print("Usage: python merge_files.py <file1> <file2> <output_file>")
        sys.exit(1)
    
    file1 = sys.argv[1]
    file2 = sys.argv[2]
    output_file = sys.argv[3]
    
    merge_files(file1, file2, output_file)
    print(f"Merged files {file1} and {file2} into {output_file}")
