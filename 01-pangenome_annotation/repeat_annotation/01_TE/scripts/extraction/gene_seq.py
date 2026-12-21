input_file = 'seq.in'
output_file = 'output.fasta'


with open(input_file, 'r') as infile, open(output_file, 'w') as outfile:
    i=0
    for line in infile:
        i=i+1
        columns = line.strip().split()
        id_col = columns[1].split("@")[0]+"NN"+str(i)
        description_col = ",".join(columns[1:14])
        sequence_col = columns[14]
        outfile.write(f'>{id_col} {description_col}seq{sequence_col}\n')


input_file = 'seq.in'
total = sum(1 for _ in open(input_file))
per = (total + 99) // 100
i = 0
f = None
for line in open(input_file):
    if i % per == 0:
        if f: f.close()
        f = open(f'output_{i//per+1}.fasta', 'w')
    i += 1
    c = line.strip().split()
    seq_id = c[1].split("@")[0] + "NN" + str(i)
    desc = ",".join(c[1:14])
    seq = c[14]
    f.write(f'>{seq_id} {desc}seq{seq}\n')

f.close()