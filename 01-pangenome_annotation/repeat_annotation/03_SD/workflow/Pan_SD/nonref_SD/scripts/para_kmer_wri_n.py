import os
import glob
import subprocess
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import argparse

def find_a_txt_files():
    return glob.glob("*.a.txt")

def get_sample_name(a_txt_file):
    return os.path.basename(a_txt_file).replace('.a.txt', '')

def filter_pairs(sample, script_path):
    a_txt = f"{sample}.a.txt"
    b_txt = f"{sample}.b.txt"
    output_file = f"filt/{sample}.end.txt"
    
    print(f"Processing file: {a_txt} and {b_txt}")
    
    os.makedirs("filt", exist_ok=True)
    
    cmd = ["Rscript", "--quiet", script_path, a_txt, b_txt, output_file]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    
    return output_file

def bash_pairs(sample):
    input_file = f"filt/{sample}.end.txt"
    output_file = f"filt/{sample}.filt.pair"
    
    cmd = f"""
    cat {input_file} | tr ':' '\\t' | awk -F '\\t' 'OFS="\\t"{{gsub(/-/, "\\t", $2);gsub(/-/, "\\t", $4);gsub(/-/,"\\t",$6);print $0;}}' | awk '((!($1 == $4 && $5 > $2 && $5 < $3) && $10 >=0.05) || ($1 == $4 && $5 > $2 && $5 < $3 && $10 > 0.5)){{print $0}}' > {output_file}
    """
    
    subprocess.run(cmd, shell=True, check=True)
    return output_file

def process_individual_pairs(sample):
    input_file = f"filt/{sample}.filt.pair"
    output_file = f"filt/{sample}.processed.pair"
    
    cmd = f"cat {input_file} | awk 'OFS=\"\\t\"{{print $1,$2,$3,$4,$5,$6}}' > {output_file}"
    subprocess.run(cmd, shell=True, check=True)
    return output_file

def process_sample(sample, script_path):
    try:
        print(f"Processing sample: {sample}")
        
        filter_pairs(sample, script_path)
        
        bash_pairs(sample)
        
        process_individual_pairs(sample)
        
        print(f"Finished processing sample: {sample}")
        return f"filt/{sample}.processed.pair"
        
    except Exception as e:
        print(f"Error processing sample {sample}: {e}")
        raise

def combine_processed_pairs(processed_files):
    output_file = "filt/beforegroup.txt"
    
    with open(output_file, 'w') as outfile:
        for file in processed_files:
            if file and os.path.exists(file):
                with open(file, 'r') as infile:
                    outfile.write(infile.read())
    
    print(f"Merged all files into: {output_file}")
    return output_file

def main():
    parser = argparse.ArgumentParser(description="Process *a.txt files in parallel")
    parser.add_argument("--threads", "-t", type=int, default=4, 
                       help="Number of parallel threads (default: 4)")
    parser.add_argument("--script", "-s", type=str,
                       help="script folder")
    args = parser.parse_args()
    
    os.makedirs("filt", exist_ok=True)
    
    a_txt_files = find_a_txt_files()
    
    if not a_txt_files:
        print("No *a.txt files found.")
        return
    
    samples = [get_sample_name(f) for f in a_txt_files]
    print(f"Found {len(samples)} samples: {samples}")
    
    processed_files = []
    with ProcessPoolExecutor(max_workers=20) as executor:
        futures = [executor.submit(process_sample, sample, args.script) for sample in samples]
        for future in as_completed(futures):
            try:
                result = future.result()
                processed_files.append(result)
            except Exception as e:
                print(f"Task failed: {e}")
                exit(1)
    combine_processed_pairs(processed_files)
    
    print("Processing complete.")

if __name__ == "__main__":
    main()
