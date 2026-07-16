# TODO need to find a good way to deal with the control (input)
'''
Notes:
	- sample table must contain samples with the subgroup "input" and will be used as input when peak calling for all samples with the same group
'''
sys.stderr.write('loading align.smk\n')

import pandas as pd
import glob
import os
import random

shell('mkdir -p data/{{bed,bigwig,coverage}}')

# note: wildcards constraints are not shared by included files
wildcard_constraints:
	srr = '([SDE]RR[0-9]+)',	# NCBI SRR accessions
	read = '((_1)|(_2))?',		# strand suffixes for pair end reads (Song 2016 dataset is all single end)
	trim = '(_trim)?',			# '_trim' or nothing
	group = '[^_]*',			# no _ allowed
	subgroup = '[^_]*',			# no _ allowed
	rep = '[^_]*'				# no _ allowed

# convert bam to bigwig
rule bam_to_bw:
	input: 
		bam = 'data/align/{group}_{subgroup}_{rep}_filtered.bam',
		index = 'data/align/{group}_{subgroup}_{rep}_filtered.bam.bai'
	output: 'data/bigwig/{group}_{subgroup}_{rep}.bw'
	log: 'logs/bam_to_bw_{group}_{subgroup}_{rep}.out'
	threads: 8
	conda: 'envs/deeptools.yaml'
	shell: 'bamCoverage -b {input.bam} --binSize 10 -p {threads} --normalizeUsing CPM -o {output} &> {log}' 

rule coverage_bedgraph:
	input:
		bam = 'data/align/{group}_{subgroup}_{rep}_filtered.bam'
	output: 'data/coverage/{group}_{subgroup}_{rep}.bg'
	log: 'logs/coverage_bedgraph_{group}_{subgroup}_{rep}.out'
	shell: 'bedtools genomecov -bg -ibam {input.bam} > {output} 2> {log}'

# convert bam to bed
rule bam_to_bed:
	input: 'data/align/{group}_{subgroup}_{rep}_filtered.bam'
	output: 'data/bed/{group}_{subgroup}_{rep}.bed'
	log: 'logs/bam_to_bed_{group}_{subgroup}_{rep}.out'
	shell: 'bedtools bamtobed -i {input} > {output} 2> {log}' 

rule bed_to_insertions:
	input: 
		bed = 'data/bed/{group}_{subgroup}_{rep}.bed',
		fai = 'data/ref/ref.fa.fai'
	output: 'data/bed/{group}_{subgroup}_{rep}_insertions.bed'
	log: 'logs/bed_to_insertions_{group}_{subgroup}_{rep}.out'
	params:
		base = 'tmp/bed_to_insertions_{group}_{subgroup}_{rep}'
	resources: mem_mb=6144
	shell: '''
	grep $'\t+' {input.bed} > {params.base}_plus.bed 2> {log}
	grep $'\t-' {input.bed} > {params.base}_minus.bed 2> {log}
	bedtools flank -l 1 -r 0 -i {params.base}_plus.bed -g {input.fai} > {params.base}_starts.bed 2> {log}
	bedtools flank -l 0 -r 1 -i {params.base}_minus.bed -g {input.fai} > {params.base}_ends.bed 2> {log}
	cat {params.base}_starts.bed {params.base}_ends.bed > {params.base}_edges.bed 2> {log}
	bedtools shift -p 5 -m -6 -i {params.base}_edges.bed -g {input.fai} > {params.base}_insertions.bed 2> {log}
	sort -k 1,1 -k2,2n {params.base}_insertions.bed > {output} 2> {log}
	rm {params.base}_plus.bed {params.base}_minus.bed {params.base}_starts.bed {params.base}_ends.bed {params.base}_edges.bed {params.base}_insertions.bed 2> {log}
	'''
	
rule insertions_to_bw:
	input: 
		bed = 'data/bed/{group}_{subgroup}_{rep}_insertions.bed',
		genome = 'data/ref/ref.fa.fai'
	output: 'data/bigwig/{group}_{subgroup}_{rep}_insertions.bw'
	log: 'logs/insertions_to_bw_{group}_{subgroup}_{rep}.out'
	params:
		base = 'tmp/insertions_to_bw_{group}_{subgroup}_{rep}'
	conda: 'envs/ucsc.yaml'
	shell: '''
	bedtools slop -b 50 -i {input.bed} -g {input.genome} > {params.base}_slop.bed 2> {log}
	bedtools genomecov -bg -i {params.base}_slop.bed -g {input.genome} > {params.base}.bg 2> {log}
	bedGraphToBigWig {params.base}.bg {input.genome} {output} &> {log}
	'''
	

# run macs2 on bed file to generate narrow peak calls
# rule peak_caller_narrow:
	# input:
		# background = 'data/align/{group}_input_grouped_filtered.bed',	# use the grouped input as background
		# chip = 'data/chip/{group}_{subgroup}_{rep}_filtered.bed'
	# output: 
		# narrowpeak = 'data/peaks/{group}_{subgroup}_{rep}.narrowPeak'
	# log: 'logs/peak_caller_narrow_{group}_{subgroup}_{rep}.out'
	# params: 
		# dir = lambda w, output: output.narrowpeak.rsplit('/', 1)[0],
		# prefix = lambda w, output: output.narrowpeak.rsplit('.', 1)[0]
	# shell:
		# '''
		# macs2 callpeak -t {input.chip} -c {input.background} \
		# --extsize {config[macs2_extsize]} --nomodel -g {config[genome_size]} -q {config[macs2_q]} \
		# -n {params.prefix} &> {log}
		# '''


######################################################## FIXME below this uses bad directory structure

# return narrowPeak output files for all replicates of a tf-treatment combination specified in wildcards
def get_replicate_peaks(w):
	reps = df_samples[(df_samples.tf == w.tf) & (df_samples.treatment == w.treatment)].rep
	return ['data/chip/{}_{}_{}_peaks/{}_{}_{}_peaks.narrowPeak'.format(w.tf, w.treatment, rep, w.tf, w.treatment, rep) for rep in reps]

# use chipr to find the reproducible peaks across replicate narrowpeak files
rule run_chipr_narrow:
	input: get_replicate_peaks
	output:
		all = 'data/output/chipr/{tf}_{treatment}_chipr/{tf}_{treatment}_chipr_all.bed',
		optimal = 'data/output/chipr/{tf}_{treatment}_chipr/{tf}_{treatment}_chipr_optimal.bed'
	log: 
		log = 'logs/run_chipr_narrow_{tf}_{treatment}.log',
		out = 'logs/run_chipr_narrow_{tf}_{treatment}.out'
	params:
		prefix = lambda w, output: output.all.split('_all.', 1)[0],
		log = lambda w, output: output.all.replace('_all.bed', '_log.txt')
	shell: 
		'''
		chipr -i {input} -o {params.prefix} -s 20 -a {config[chipr_alpha]} &> {log.out}
		mv {params.log} {log.log}
		'''

# rule remove_exons_from_peaks:
	# input: 
		# peaks = 'data/output/chipr/{tf}_{treatment}_chipr/{tf}_{treatment}_chipr_optimal.bed',
		# gff = 'data/ref/ref.gff'
	# output: 'data/output/chipr/{tf}_{treatment}_chipr/{tf}_{treatment}_chipr_optimal_exonless.bed'
	# log: 'logs/remove_exons_from_peaks_{tf}_{treatment}.out'
	# params:
		# tmp_exon = 'tmp/ref_exons.gff'
	# shell: 
		# '''
		# grep $'\\tCDS\\t' {input.gff} > {params.tmp_exon}
		# bedtools subtract -a {input.peaks} -b {params.tmp_exon} | awk '$3 - $2 >= {config[min_peak_size]}' > {output}
		# '''

# create a BED of intergenic regions for use in making MEME-ChIP controls
rule intergenic_bed:
	input: 'data/ref/ref.gff'
	output: 'data/ref/ref_intergenic.bed'
	params:
		tmp_chr = 'tmp/intergenic_bed_chromosomes.gff',
		tmp_exon = 'tmp/intergenic_bed_exons.gff'
	shell: 
		'''
		grep $'\\tchromosome\\t' {input} > {params.tmp_chr}
		grep $'\\texon\\t' {input} > {params.tmp_exon}
		bedtools subtract -a {params.tmp_chr} -b {params.tmp_exon} | gff2bed > {output}
		rm {params.tmp_chr}
		rm {params.tmp_exon}
		'''

# create a control sequence for MEME-ChIP for a given TF-treatment combination
rule meme_chip_control:
	input:
		intergenic = 'data/ref/ref_intergenic.bed',
		peaks = 'data/output/chipr/{tf}_{treatment}_chipr/{tf}_{treatment}_chipr_optimal.bed',
		ref = 'data/ref/ref.fa'
	output: 
		fasta = 'data/meme_controls/{tf}_{treatment}_intergenic.fa'
	params:
		tmp_bed = lambda w, output: output.fasta.rsplit('.', 1)[0] + '.bed'
	shell: 
		'''
		python3.7 scripts/sample_bed.py --seed {config[meme_control_seed]} --population {input.intergenic} --distribution {input.peaks} \
		--num_features {config[num_meme_control_features]} -o {params.tmp_bed}
		bedtools getfasta -fi {input.ref} -bed {params.tmp_bed} -fo {output.fasta}
		'''

# convert ChIP-R peak BED file into a fasta for MEME-ChIP motif discovery
rule peak_fasta:
	input:
		peaks = 'data/output/chipr/{tf}_{treatment}_chipr/{tf}_{treatment}_chipr_optimal.bed',
		fasta = 'data/ref/ref.fa'
	output: 'tmp/{tf}_{treatment}_peaks.fa'
	shell: 'bedtools getfasta -fi {input.fasta} -bed {input.peaks} -fo {output}'

# discover motifs enriched in peaks
rule meme_chip:
	input: 
		fasta = 'tmp/{tf}_{treatment}_peaks.fa',
		control = 'data/meme_controls/{tf}_{treatment}_intergenic.fa'
	output:	# produces more than just these 2 files
		meme = 'data/meme/{tf}_{treatment}_meme/combined.meme',
		background = 'data/meme/{tf}_{treatment}_meme/background'
	log: 'logs/meme_chip_{tf}_{treatment}.out'
	params: 
		out_dir = lambda w, output: output.meme.rsplit('/', 1)[0]
	threads: 1	# meme sometimes throws an error when trying to reserve multiple cores
	# TODO use ATAC-seq or intergenic control peaks as control 
	# FIXME use repeat masked fasta (recommended but I can't find one)
	shell: 'meme-chip -oc {params.out_dir} -meme-p {threads} -fimo-skip -neg {input.control} {input.fasta} &> {log}'

# download known motifs from JASPAR as a single combined file in MEME format
rule download_jaspar_pfms:
	output: 'data/jaspar/jaspar.txt'
	shell: 'wget --no-verbose -O {output} {config[jaspar_pfms]}'

# extract the motifs for a single TF from the JASPAR motif file
rule jaspar_meme_for_tf:
	input: 'data/jaspar/jaspar.txt'
	output: 'data/jaspar/{tf}.meme'
	run:
		ret = []
		with open(input[0], 'r') as f:
			blocks = f.read().split('\n\n')
			ret += blocks[0:4]	# this is the header
			for b in blocks[4:]:	# add any motifs whose first line ends in '.{TF}'
				tf_name = config['song_to_jaspar_name'][wildcards.tf] if wildcards.tf in config['song_to_jaspar_name'] else wildcards.tf
				if b.split('\n', 1)[0].rsplit('.', 1)[-1] == tf_name:
					ret.append(b)
		with open(output[0], 'w') as f: 
			f.write('\n\n'.join(ret))

# merge the motif MEME file generated with MEME-ChIP with the JASPAR file
rule merge_discovered_and_jaspar_memes:
	input:
		discovered = 'data/meme/{tf}_{treatment}_meme/combined.meme',
		jaspar = 'data/jaspar/{tf}.meme'
	output: 'data/meme/{tf}_{treatment}_meme/combined_merged.meme'
	run:	# this keeps the header of the discovered motifs (including background frequencies)
		ret = ''
		with open(input.discovered, 'r') as f:
			ret += f.read()							# use the whole MEME-ChIP file
		with open(input.jaspar, 'r') as f:
			ret += f.read().split('\n\n', 4)[-1]	# don't use the header of the JASPAR file
		with open(output[0], 'w') as f:
			f.write(ret)

# using the merged motif file, find occurences in the peaks with MEME FIMO
rule fimo:
	input:
		motifs = 'data/meme/{tf}_{treatment}_meme/combined_merged.meme',
		peak_fasta = 'tmp/{tf}_{treatment}_peaks.fa',
		background = 'data/meme/{tf}_{treatment}_meme/background'	# use the same background as MEME-ChIP
	output: 'data/meme/{tf}_{treatment}_meme/fimo_out/fimo.gff'
	log: 'logs/fimo_{tf}_{treatment}.out'
	params:
		out_dir = lambda w, output: output[0].rsplit('/', 1)[0],
		tmp_gff = lambda w: 'tmp/{}_{}_fimo.gff'.format(w.tf, w.treatment)
	shell:	
		# if statement used in case the motif file is empty
		# awk is used to add 1 to the start and end position of output to correct for 0 vs 1-based positions. Ignores rows without 9 columns
		'''
		if grep -q MOTIF {input.motifs}; then
			fimo --parse-genomic-coord --bgfile {input.background} --oc {params.out_dir} --thresh {config[fimo_p_thresh]} {input.motifs} {input.peak_fasta} &> {log}
			mv {output} {params.tmp_gff}
			awk 'BEGIN {{OFS="\\t"}}; {{if (NF!=9) {{print}} else {{print $1, $2, $3, $4+1, $5+1, $6, $7, $8, $9}}}}' {params.tmp_gff} > {output}
			rm {params.tmp_gff}
		else
			mkdir -p data/meme/{wildcards.tf}_{wildcards.treatment}_fimo
		fi
		'''

# create a bed file of peaks with motifs, peaks without motifs, and the motifs in peaks
rule peaks_with_and_without_motifs:
	input: 
		fimo = 'data/meme/{tf}_{treatment}_meme/fimo_out/fimo.gff',
		peaks = 'data/output/chipr/{tf}_{treatment}_chipr/{tf}_{treatment}_chipr_optimal.bed'
	output: 
		peaks = directory('data/output/peaks_with_motifs/{tf}_{treatment}_peaks_with_motifs')
	run:
		def extract_id(att):	# gets the motif id from a gff attribute string
			return att.split('ID=', 1)[1].split(';')[0].rsplit('-', 2)[0]
		
		shell(f'rm -r {output.peaks} &> null || true')
		shell(f'mkdir {output.peaks}')
		
		df = pd.read_table(input.fimo, comment='#', names='chr source type start end score strand phase att'.split())
		motifs = set(df.att.apply(extract_id))
		for motif in motifs:
			shell(f'grep \'ID={motif}\' {input.fimo} | bedtools intersect -wa -u -a {input.peaks} -b stdin > \
					{output.peaks}/{wildcards.tf}_{wildcards.treatment}_{motif}_peaks_with_motif.bed')
			shell(f'grep \'ID={motif}\' {input.fimo} | bedtools intersect -wa -u -a stdin -b {input.peaks} | gff2bed > \
					{output.peaks}/{wildcards.tf}_{wildcards.treatment}_{motif}_motifs_in_peaks.bed')
			shell(f'grep \'ID={motif}\' {input.fimo} | bedtools subtract -A -a {input.peaks} -b stdin > \
					{output.peaks}/{wildcards.tf}_{wildcards.treatment}_{motif}_peaks_without_motif.bed')

# calculate the number of peaks containing motifs determined by MEME-ChIP
# output contains: num_total_peaks peak_file_name \n num_peaks_with_motif_1 motif_1_id \n ... FIXME I think this is wrong now
rule num_peaks_with_motifs:
	input: 
		total = 'data/output/chipr/{tf}_{treatment}_chipr/{tf}_{treatment}_chipr_optimal.bed',
		with_motif = 'data/output/peaks_with_motifs/{tf}_{treatment}_peaks_with_motifs/'
	output: 'data/meme/{tf}_{treatment}_meme/{tf}_{treatment}_peaks_with_motifs.txt'
	shell:
		'''
		wc -l {input.total} > {output}
		wc -l {input.with_motif}/* >> {output}
		echo "" >> {output}
		'''

# returns all the files rule count_peaks needs to generate for a TF-treatment combination
def get_all_num_peaks_with_motifs(w):
	df = df_samples_no_mock.drop_duplicates(subset=['tf', 'treatment'])
	return expand('data/meme/{tf}_{treatment}_meme/{tf}_{treatment}_peaks_with_motifs.txt', zip, tf=df.tf, treatment=df.treatment)

# merge outputs of rul num_peaks_with_motifs
rule merge_num_peaks_with_motifs:
	input: get_all_num_peaks_with_motifs
	output: 'data/output/metadata/motif_counts.txt'
	shell: 'cat {input} > {output}'

# calculate the number of reads in MACS2 peaks and ChIP-R peaks for a single sample
rule frip:
	input:
		reads = 'data/chip/{tf}_{treatment}_{rep}_filtered.bed',
		macs2_peaks = 'data/chip/{tf}_{treatment}_{rep}_peaks/{tf}_{treatment}_{rep}_peaks.narrowPeak',
		chipr_peaks = 'data/output/chipr/{tf}_{treatment}_chipr/{tf}_{treatment}_chipr_optimal.bed'
	output: 'data/frip/{tf}_{treatment}_{rep}.txt'	# output will contain: total reads\n reads in macs2 peaks\n reads in chipr peaks
	shell: # FIXME this won't work for paired end (current dataset is single end)
		'''
		mkdir -p data/frip/
		wc {input.reads} -l > {output}
		bedtools intersect -a {input.reads} -b {input.macs2_peaks} -wa -u | wc -l >> {output}
		bedtools intersect -a {input.reads} -b {input.chipr_peaks} -wa -u | wc -l >> {output}
		'''

# merge the outputs of rule frip into a single file
rule merge_frips:
	input: lambda w: expand('data/frip/{tf}_{treatment}_{rep}.txt', zip, tf=df_samples_no_mock.tf, treatment=df_samples_no_mock.treatment, rep=df_samples_no_mock.rep)
	output: 'data/output/metadata/frips.txt'
	shell: 
		'''
		rm {output} &> null || true
		for f in {input}
		do
			echo "#$f" >> {output}
			cat $f >> {output}
		done
		'''

# merge the Bowtie2 align logs into a single file
rule merge_align_logs:
	input: lambda w: expand('logs/align_fastq_{tf}_{treatment}_{rep}.out', zip, tf=df_samples.tf, treatment=df_samples.treatment, rep=df_samples.rep)
	output: 'data/output/metadata/align_logs.txt'
	shell: 
		'''
		rm {output} &> null || true
		for f in {input}
		do
			echo "#$f" >> {output}
			cat $f >> {output}
		done
		'''

# count the number of MACS2, ChIP-R all, and ChIP-R optimal peaks for a TF-treatment combination
rule peak_counts:
	input: 
		rep_peaks = get_replicate_peaks,
		all_peaks = 'data/output/chipr/{tf}_{treatment}_chipr/{tf}_{treatment}_chipr_all.bed',
		optimal_peaks = 'data/output/chipr/{tf}_{treatment}_chipr/{tf}_{treatment}_chipr_optimal.bed'
	output: 'data/peak_counts/{tf}_{treatment}.txt'
	shell: 'wc -l {input.rep_peaks} {input.all_peaks} {input.optimal_peaks} > {output}'

# returns all the files rule count_peaks needs to generate for a TF-treatment combination
def get_all_peak_counts(w):
	df = df_samples_no_mock.drop_duplicates(subset=['tf', 'treatment'])
	return expand('data/peak_counts/{tf}_{treatment}.txt', zip, tf=df.tf, treatment=df.treatment)

# merge all the peak count files generated by rule count_peaks
rule merge_peak_counts:
	input: get_all_peak_counts
	output: 'data/output/metadata/peak_counts.txt'
	shell: 'cat {input} > {output}'

# counts the number of peaks overlapping an exon for each TF-treatment combination
rule num_peaks_in_cds:
	input:
		gff = 'data/ref/ref.gff',
		peaks = 'data/output/chipr/{tf}_{treatment}_chipr/{tf}_{treatment}_chipr_optimal.bed'
	output: 'data/num_peaks_in_cds/{tf}_{treatment}.txt'
	shell:
		'''
		mkdir data/num_peaks_in_cds &> null || true
		wc -l {input.peaks} > {output}
		grep $'\\tCDS\\t' {input.gff} | bedtools intersect -a {input.peaks} -b stdin -u | wc -l >> {output}
		'''

# returns names of all peaks_in_exons files
def get_all_num_peaks_in_exons(w):
	df = df_samples_no_mock.drop_duplicates(subset=['tf', 'treatment'])
	return expand('data/num_peaks_in_exons/{tf}_{treatment}.txt', zip, tf=df.tf, treatment=df.treatment)

rule merge_num_peaks_in_exons:
	input: get_all_num_peaks_in_exons
	output: 'data/output/metadata/num_peaks_in_exons.txt'
	shell: 'cat {input} > {output}'