#!/usr/bin/env python3
import os
import glob
import subprocess
import argparse
from concurrent.futures import ProcessPoolExecutor
import sys

def load_config():
    config = {
        'base_dir': None,
    }
    return config

def find_working_folders(base_dir):
    all_folders = glob.glob(os.path.join(base_dir, "*/"))
    print(f"All folders found: {all_folders}")
    
    exclude_folders = ['minimapsplit', 'minimapspnow', 'endfilt', 'split']
    folder_names = [
        os.path.basename(f.rstrip('/')) 
        for f in all_folders 
        if os.path.basename(f.rstrip('/')) not in exclude_folders
    ]
    print(f"Folders to process: {folder_names}")
    return folder_names


def process_single_folder(folder_name, base_dir,script):
    try:
        txt_file = folder_name+"/"+folder_name+".txt"
        clu1_file =folder_name+"/"+folder_name+".clu1"
        log_file = os.path.join(base_dir, folder_name, f"{folder_name}.log")
        cmd = [
            "Rscript", 
            script,
            txt_file,
            clu1_file,
            folder_name,
            base_dir
        ]
        
        print(f"Running command: {' '.join(cmd)}")
        
        with open(log_file, 'w') as log_f:
            result = subprocess.run(cmd, stdout=log_f, stderr=subprocess.PIPE, text=True)
        
        if result.returncode == 0:
            print(f"Successfully processed folder: {folder_name}")
            return True
        else:
            print(f"Failed to process folder {folder_name}: {result.stderr}")
            return False
            
    except Exception as e:
        print(f"Exception while processing folder {folder_name}: {e}")
        return False

def create_allclus_file(base_dir):
    allclus_file = os.path.join(base_dir, "allclus")
    try:
        with open(allclus_file, 'w') as f:
            f.write("# All clusters processed\n")
        print(f"Creating allclus file: {allclus_file}")
        return True
    except Exception as e:
        print(f"Failed to create allclus file: {e}")
        return False

def main():
    parser = argparse.ArgumentParser(description="Run R scripts in folders in parallel")
    parser.add_argument("--base_dir", "-b", required=True, 
                       help="Base directory path")
    parser.add_argument("--threads", "-t", type=int, default=10,
                       help="Number of parallel threads (default: 10)")
    parser.add_argument("--script", "-s",help="script directory")
    args = parser.parse_args()
    if not os.path.exists(args.base_dir):
        print(f"Error: Base directory not found: {args.base_dir}")
        sys.exit(1)
    

    
    folder_names = find_working_folders(args.base_dir)
    
    if not folder_names:
        print("No folders to process.")
        sys.exit(0)
    
    print(f"Found {len(folder_names)} folders to process")
    
    
    successful_folders = []
    failed_folders = []
    
    with ProcessPoolExecutor(max_workers=args.threads) as executor:
        future_to_folder = {
            executor.submit(process_single_folder, folder, args.base_dir,args.script): folder 
            for folder in folder_names
        }
        
        for future in future_to_folder:
            folder_name = future_to_folder[future]
            try:
                success = future.result()
                if success:
                    successful_folders.append(folder_name)
                else:
                    failed_folders.append(folder_name)
            except Exception as e:
                print(f"Unexpected error processing folder {folder_name}: {e}")
                failed_folders.append(folder_name)
    
    if failed_folders:
        print(f"Error: Failed to process these folders: {failed_folders}")
        print(f"Successfully processed folders: {successful_folders}")
        print(f"Number of failed folders: {len(failed_folders)}")
        sys.exit(1)
    
    print(f"Successfully processed all {len(successful_folders)} folders")
    
    base_dir=args.base_dir
    cmd = f'find {base_dir} -name "*_largecluster.txt" -exec cat {{}} + > largecluster.bed || touch largecluster.bed; ' \
          f'find {base_dir} -name "*_cluster.bed" -exec cat {{}} + > cluster.txt || touch cluster.txt; ' \
          f'cat largecluster.bed cluster.txt > {base_dir}/allclus'
    subprocess.run(cmd, shell=True, check=True)


if __name__ == "__main__":
    main()
