import sys
source, prefix, target = sys.argv[1:]
seen = set()
with open(source) as src, open(target, 'w') as dest:
    for line in src:
        if line.startswith('>'):
            name = line[1:].split()[0]
            if name.startswith(prefix):
                name = name[len(prefix):]
            if name in seen:
                raise ValueError('Duplicate reference contig ' + name)
            seen.add(name)
            line = '>' + name + '\n'
        dest.write(line)
