DATASETS = ['10X_multiome']
BIN="Scripts"
HG38 = "TMPDATA/hg38/hg38.p13.chrom.sizes.txt"
SAMPLE=["10X_multiome"]

rule ATAC_preprocessing:
	input:
		input_dir = lambda wildcards: os.path.join(DATA_DIR, wildcards.sample)
	output:
		output_dir = lambda wildcards: os.path.join(RESULTS_DIR, wildcards.sample, "R_objects/processed_ATAC_cds.rds")
	params:
		bin = os.path.join({BIN},"preprocessing")	
	shell:
		"""
		Rscript {param.bin}/ATAC_preproc.R {input_dir} {output_dir} {HG38}
		"""

rule calculate_co_accessibility:
	input:
		input_file = lambda wildcards: os.path.join(RESULTS_DIR, wildcards.sample, "R_objects/processed_ATAC_cds.rds")
	output:
		output_file= lambda wildcards: os.path.join(RESULTS_DIR, wildcards.sample, "connections/connection_table.csv")
	params:
		bin = os.path.join({BIN},"preprocessing")
	shell:
		"""
		Rscript {parma.bin}/co_accessiblity_calculation.R {input_file} {output_file} 
		"""


