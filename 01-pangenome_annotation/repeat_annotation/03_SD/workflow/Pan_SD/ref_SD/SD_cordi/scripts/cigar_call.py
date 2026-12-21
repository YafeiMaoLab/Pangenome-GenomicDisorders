


import subprocess
from Bio import SeqIO
import re
from multiprocessing import Pool
import time
import argparse
parser = argparse.ArgumentParser(description='CIGAR-CALCULATE')
parser.add_argument('--paf', help='alignment paf file')
parser.add_argument('--o', help='output file')
args = parser.parse_args()







paf=args.paf
with open(paf, 'r') as infile:
	all_lines = infile.readlines()


with open(args.o, 'w') as outfile:
	outfile.write(f"ref_chr\tref_start\tref_end\tque_chr\tque_start\tque_end\tmatch_base\tmismatch_base\torient\tidentity\talign_len\n")
	i=0
	for line in all_lines:
		i=i+1
		print(i)
		columns = line.split('\t')
		parts = re.split('[:-]', columns[0])
		refchr=parts[0]
		refs=int(parts[1])+int(columns[2])-1
		refe=int(parts[1])+int(columns[3])-1
		ori=columns[4]
		parts = re.split('[:-]', columns[5])
		quechr=parts[0]
		ques=int(parts[1])+int(columns[7])-1
		quee=int(parts[1])+int(columns[8])-1
		m=int(columns[9])
		alignlen=int(columns[10])
		for xx in columns:
			if xx.startswith('cg'):
				CIGARstr = xx
				break
		index_of_first_digit = next((index for index, char in enumerate(CIGARstr) if char.isdigit()), None)
		CIGARstr =CIGARstr[index_of_first_digit:]
		matches = re.finditer(r'((?!1[DI])\d+[X])', CIGARstr)
		total_sum = 0
		for match in matches:
			matched_str = match.group(1)
			number_str = matched_str.replace("X", "")
			total_sum += int(number_str)
		mis=total_sum
		iden=m/(m+mis)
		matchindel=m/alignlen
		if refs==ques and refe==quee:
			continue
		outfile.write(f"{quechr}\t{ques}\t{quee}\t{refchr}\t{refs}\t{refe}\t{m}\t{mis}\t{ori}\t{iden}\t{alignlen}\t{matchindel}\n")
	



