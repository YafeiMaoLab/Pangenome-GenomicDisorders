import argparse
import pandas as pd

parser = argparse.ArgumentParser(description='TRF2BED')
parser.add_argument('--i', help='input file')
parser.add_argument('--o', help='output file')
args = parser.parse_args()
trf = []
header = '#chr start end PeriodSize CopyNumber ConsensusSize PercentMatches PercentIndels Score A C G T Entropy Motif Sequence'.split()		
datf=args.i
with open(datf, 'r') as dat:
	for line in dat:
		splitline = line.split()
		if( line.startswith("Sequence:") ):
			chrom = int(line.split()[1].strip())
		elif( line.startswith("@") ):
			chrom = splitline[0][1:].strip()
		else:
			try:
				try:
					int(splitline[0])
				except ValueError:
					continue
				trf.append([chrom] + splitline[ 0: (len(header)-1) ] )
			except IndexError:
				pass
trf = pd.DataFrame(trf, columns=header)
print(trf.shape)

trf["start"] = trf["start"].astype(int)
trf.sort_values(by=["#chr", "start"], inplace=True)
print("done sorting trf")

trf.to_csv(args.o, sep="\t", index=False)