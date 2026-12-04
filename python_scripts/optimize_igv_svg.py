#!/usr/bin/env python
# coding: utf-8

# In[ ]:


import sys
import os
import gtools
from collections import Counter
import numpy as np
import argparse
import xml.etree.ElementTree as ET


# In[ ]:


parser = argparse.ArgumentParser(description='''
Optimizes an SVG file generated from IGV bigwig visualization. Any group containing more than 100 rect elements (i.e. each bigwig track) 
will be converted into a single path object. This reduces file size and massively improves performance in Illustrator. Output file is 
written to standard out.
This script takes advantage of certain properties of the IGV bigwig output and will not work on tracks without these properties:
- Each rect in the group has the same bottom edge y position
- Each rect in the group has integer coordinates
    ''')
parser.add_argument(dest='input', metavar='INPUT_FILE', type=str, 
                   help='BAM file to call from. Must be coordinate sorted and have an index file')

try: # run this if in a jupyter notebook
    get_ipython()
    print('Determined code is running in Jupyter')
    if os.getcwd()[:8] != '/scratch': # switch to the scratch directory where all the data files are
        os.chdir(f'/scratch/cam02551/{os.getcwd().split("/")[-2]}')
    args = parser.parse_args('figs/chip_1.svg'.split()) # used for testing
except: # run this if in a terminal
    args = parser.parse_args()

sys.stderr.write('Running optimize_igv_svg.py with arguments:\n' + '\n'.join([f'{key}={val}' for key, val in vars(args).items()]) + '\n')

if not os.path.isfile(args.input):
    sys.stderr.write('ERROR: input file {} does not exist\n'.format(args.input))
    exit()


# In[ ]:


svg_ns = '{http://www.w3.org/2000/svg}'


# In[ ]:


# load the input
tree = ET.parse(args.input)
root = tree.getroot()


# In[ ]:


to_remove = [] # groups from which to remove all rect elements

for e in root.iter():
    if e.tag != f'{svg_ns}g': # skip elements that aren't groups
        continue

    # skip groups with <100 rects
    tags = Counter([c.tag for c in e])
    if tags[f'{svg_ns}rect'] < 100:
        continue

    sys.stderr.write(f'considering merge within group {e.attrib} containing: {tags}\n')

    # get all rects, sort by height
    rects = sorted([c for c in e if c.tag == f'{svg_ns}rect'], key=lambda x: int(x.attrib['height']))

    # get the bottom edge y position of all rects, skip group if more than one rect bottom
    bottoms = {int(x.attrib['y']) + int(x.attrib['height']) for x in rects}
    if len(bottoms) > 1:
        sys.stderr.write(f'\tnot merging due to multiple rect bottom edge heights: {bottoms}\n\n')
        continue
    bottom = list(bottoms)[0]

    # skip groups with negative width rects
    if min([int(x.attrib['width']) for x in rects]) < 0:
        sys.stderr.write(f'\tnot merging due to a negative width on at least one rect\n\n')
        continue

    # make an array representing the bigwig track, where heights[x] is the height of the bigwig from position [x, x+1)
    min_x = min([int(x.attrib['x']) for x in rects])
    max_x = max([int(x.attrib['x']) + int(x.attrib['width']) for x in rects])
    heights = np.zeros(max_x - min_x, dtype=int)
    for r in rects:
        heights[int(r.attrib['x']):int(r.attrib['x']) + int(r.attrib['width'])] = int(r.attrib['height'])

    # construct a path from the array
    path = f'M {min_x} {bottom}' # move to bottom left position
    last_h = 0
    last_x = min_x
    for x, h in enumerate(heights):
        if h == last_h and x < len(heights) - 1:
            continue
        path += f' h {x - last_x} v {last_h - h}' # add a line horizontaly and vertically
        last_h = h
        last_x = x
    path += f' h 1 v {last_h} Z' # add one extra horizontal line, a line down to the base, then close the path

    # add the path element to the group
    e_path = ET.Element(f'{svg_ns}path')
    e_path.set('d', path)
    e_path.set('stroke', 'none')
    e.append(e_path)

    
    # j = 0
    # for r in rects:
    #     print(r.tag, r.attrib)
    #     j += 1
    #     if j > 50:
    #         break
    to_remove.append(e)
    sys.stderr.write('\tsuccessfully merged\n\n')


# In[ ]:


sys.stderr.write('removing rects\n')
for e in to_remove:
    for r in [x for x in e if x.tag == f'{svg_ns}rect']:
        e.remove(r)


# In[ ]:


sys.stderr.write('writing output\n')
tree.write(sys.stdout, encoding='unicode')


# In[ ]:




