# Pan-cancer proteomic map of 949 human cell lines

In this repository you can find all data and analysis files generated as part of project, particularly large files which do not fit in the size restrictions of the supplementary tables.


| Proteomics data													| Description																																		|
| ----------------------------------------------------------------- |:--------------------------------------------------------------------------------------------------------------------------------------------------|
| ProCan-DepMapSanger_protein_matrix_8498_replicates.txt			| Proteomics data for the entire set of 8,498 quantified proteins at the replicate level. 															|
| ProCan-DepMapSanger_protein_matrix_8498_averaged.txt				| Proteomics data for the entire set of 8,498 quantified proteins at the cell line level, averaged across all the replicates. 						|
| ProCan-DepMapSanger_mapping_file_averaged.txt						| Metadata and name mapping information for samples at the cell line level. 																		|
| ProCan-DepMapSanger_mapping_file_replicates.txt					| Metadata and name mapping information for samples at the replicate level. 																		|
| ProCan-DepMapSanger_protein_matrix_6692_averaged.txt				| Proteomics data for 6,692 proteins supported by measuring more than one peptide at the cell line level, averaged across all the replicates. 		|
| ProCan-DepMapSanger_protein_matrix_6692_replicates.txt			| Proteomics data for 6,692 proteins supported by measuring more than one peptide at the replicate level. 											|
| ProCan-DepMapSanger_peptide_counts_per_protein_per_sample.txt		| 6864 MS runs x 8498 proteins, contains peptide counts for each protein per sample. Required for filtering from the 8498 to 6692 protein matrix. 	|



| Drug response data										| Description																					|
| --------------------------------------------------------- |:----------------------------------------------------------------------------------------------|
| DrugResponse_PANCANCER_GDSC1_GDSC2_20200602.csv			| Drug response data, including drugs and cell lines metadata (e.g. drug canonical targets). 	|



| Analysis generated files											| Description																																|
| ------------------------------------------------------------------|:------------------------------------------------------------------------------------------------------------------------------------------|
| lm_associations_drug_protein_matrix_6692_averaged.csv.gz			| Linear regression associations Drug - Protein.																							|
| lm_associations_crispr_protein_matrix_6692_averaged.csv.gz		| Linear regression associations CRISPR-Cas9 - Protein.																						|
| score_dl_min300_ic50_eg_id_20211005.csv							| DeepOmicNet predictive performance on drugs that have at least 300 cell lines screened, evaluated using Pearson correlation coefficient.	|
| score_dl_crispr_protein_20211005.csv								| DeepOmicNet predictive performance on gene essentiality, evaluated using Pearson correlation coefficient. 								|
| MultiOmics_DIANN.hdf5												| MOFA analysis exported HDF5 file containing datasets and configurations.																	|
