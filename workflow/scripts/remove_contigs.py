import os
import sys

target=sys.argv[1]
antitarget=sys.argv[2]

def process_file(target):
    chromosomes = ['chr'+str(i) for i in range(1, 23)]+['chrX', 'chrY']
    with open(target) as handle:
        targets=handle.readlines()
    with open(target, 'w') as handle:
        for line in targets:
            chromosome=line.split('\t')[0]
            if 'chr' not in chromosome:
                chromosome='chr'+chromosome
            if chromosome in chromosomes:
                handle.write(line)

process_file(target)
process_file(antitarget)