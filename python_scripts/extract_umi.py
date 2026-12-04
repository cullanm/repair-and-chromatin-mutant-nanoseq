#!/usr/bin/env python
# coding: utf-8

# In[ ]:


from tqdm import tqdm
from time import time
import argparse
import gtools
import os
import sys


# In[ ]:


parser = argparse.ArgumentParser(description='''
Takes a set of fastq files as input and extracts a pattern from the start of each read to append to the read name. For example, with --patterns 
.111++222 and --separator '_' base 1 will be deleted, 2-4 will be moved to the read name after a '_', 5-6 will remain in the read, and 7-9 will 
be moved to the read name after another '_' (see below). Both read1 and read2 extracted bases will be added to the name of both reads, so the 
final read name will be original_name_{read1 2-4}{read2 2-4}_{read1 7-9}{read2 7-9}. Changing the pattern to -222++111 would place bases 7-9 
before bases 2-4 in the read name. 
|n
read1 input:|n
@read_id info|n
CCGATCGAGCTGTAGTCGT|n
|n
read2 input:|n
@read_id info|n
TTTACGAGGTGGCAGGCGT|n
|n
read1 output:|n
@read_id_CGATTA_GAGAGG info|n
    TC   CTGTAGTCGT (the true output will not have spaces on this line)|n
|n
read2 output:|n
@read_id_CGATTA_GAGAGG info|n
    CG   TGGCAGGCGT (the true output will not have spaces on this line)
    ''', formatter_class=gtools.EscapeFormatter)
parser.add_argument(dest='fastqs', metavar='FASTQ', type=str, nargs='+',
                   help='list of input fastq files and where to write the output fastq files (e.g. READ1_FASTQ READ2_FASTQ READ1_OUTPUT READ2_OUTPUT). \
                   Supports any number of reads per spot (single, paired end, etc)')
parser.add_argument('-p', '--patterns', dest='patterns', metavar='PATTERN', type=str, required=True, nargs='+',
                   help='patterns instructing which bases to extract (integer 1-9), keep (+), or delete (.) from each read. Supports either using one pattern \
                   for all reads or using a different pattern for each')
parser.add_argument('-s', '--separator', dest='separator', metavar='STR', type=str, default='_',
                   help='separator between the initial read id and the UMI (default: _). Note, SAM file format does not allow whitespace in the read id')

try: # run this if in a jupyter notebook
    get_ipython()
    args = parser.parse_args('tests/test_extract_barcode/helptest_1.fastq tests/test_extract_barcode/helptest_2.fastq tests/test_extract_barcode/out_1.fastq tests/test_extract_barcode/out_2.fastq --patterns .111++222'.split()) # used for testing
except: # run this if in a terminal
    args = parser.parse_args()

if len(args.fastqs) % 2 != 0:
    sys.exit('ERROR: unequal number of input and output fastqs\n')
input_fastqs = args.fastqs[:len(args.fastqs) // 2]
output_fastqs = args.fastqs[len(args.fastqs) // 2:]

for f in output_fastqs:
    if '/' in f:
        os.makedirs(os.path.dirname(f), exist_ok=True)

if len(args.patterns) == 1:
    args.patterns = [args.patterns[0]] * len(input_fastqs)
elif len(args.patterns) != len(input_fastqs):
    sys.exit('ERROR: number of --patterns must be either one or the number of input fastqs\n')

num_extracts = 0
for p in args.patterns:
    for c in p:
        if c == 0:
            sys.exit('ERROR: 0 is not allowed in --patterns\n')
        if c.isdecimal():
            num_extracts = max(int(c), num_extracts)

sys.stderr.write('Running extract_umis.py with arguments:\n' + '\n'.join([f'{key}={val}' for key, val in vars(args).items()]) + '\n')


# In[ ]:


fins = [open(f, 'r') for f in input_fastqs]
fouts = [open(f, 'w') for f in output_fastqs]

def cleanup():
    for i, f in enumerate(fouts):
        f.close()
        try:
            os.remove(output_fastqs[i])
        except FileNotFoundError:
            pass
    for f in fins:
        f.close()

line = 0
reads = [['', '', '', ''] for f in fins] # read id, sequence, plus, and quality for each read
bar = tqdm(position=0, miniters=20000)
while True:

    # parse the next 4 lines of each file into reads
    try:
        for i, f in enumerate(fins):
            for j in range(4):
                reads[i][j] = next(f)
    except StopIteration: # if at end of file
        break

    # do some checks on the first 1000 lines to make sure these are fastq files
    if line < 1000:
        if sum([reads[i][0][0] != '@' for i in range(len(fins))]) > 0:
            cleanup()
            sys.exit(f'ERROR: fastq file has unexpected format at line {line}, does not follow a repeating 4 field pattern starting with @\n')
        if len(set([reads[i][0].split(' ', 1)[0] for i in range(len(fins))])) > 1:
            cleanup()
            sys.exit(f'ERROR: reads are not in matched order across files at line {line}\n')

    # extract all the integer groups into "appends" and remove the necessary bases from the sequence and qual lines
    appends = ['' for x in range(num_extracts + 1)] # note index 0 should be an empty string
    for i, fin in enumerate(fins):
        new_seq = ''
        new_qual = ''
        for j, code in enumerate(args.patterns[i]):
            if code.isdecimal():
                appends[int(code)] += reads[i][1][j]
            elif code == '.':
                pass
            elif code == '+':
                new_seq += reads[i][1][j]
                new_qual += reads[i][3][j]
            else:
                cleanup()
                sys.exit(f'ERROR: unrecognized character "{code}" in --patterns\n')
        reads[i][1] = new_seq + reads[i][1][len(args.patterns[i]):]
        reads[i][3] = new_qual + reads[i][3][len(args.patterns[i]):]

    # write the updated reads to output
    for i in range(len(fins)):
        pre = reads[i][0].split(None, 1)[0]
        reads[i][0] = args.separator.join([pre] + appends[1:]) + reads[i][0][len(pre):] # change read name to have the integer groups
        fouts[i].write(reads[i][0])
        fouts[i].write(reads[i][1])
        fouts[i].write(reads[i][2])
        fouts[i].write(reads[i][3])
            
    line += 4
    bar.update()
    
for f in fins:
    f.close()
for f in fouts:
    f.close()

