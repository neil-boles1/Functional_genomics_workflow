\# Input Data Requirements



The original research datasets are not included in this

repository.



All refactored scripts should be executed from the repository

root.



\## Reference Genome



GRCh38 (hg38)



\## Directory Structure



| Directory | Description |

| --- | --- |

| data/peaks/ | Genomic peak sets in BED4 format |

| data/gene\_sets/ | Gene lists for PEGS |

| data/diffbind/ | Differential peak analysis results |

| data/rna\_seq/ | Differential gene expression results |

| data/galaxy/ | Peak-gene interval intersection results |

| data/tads/ | Topologically associating domain coordinates |

| data/pegs/ | Processed PEGS results |



\## BED4 Peak Files



Tab-delimited files containing four columns:



\- Chromosome

\- Start coordinate

\- End coordinate

\- Peak identifier



\## Gene Sets



Text files containing gene identifiers for peak-gene

enrichment analysis.



\## Galaxy Intersection Files



Tab-delimited files without a header, containing the

following columns in order:



1\. chr\_tss

2\. start\_tss

3\. end\_tss

4\. gene\_name

5\. chr\_peak

6\. start\_peak

7\. end\_peak

8\. peak\_id

9\. mean\_intensity

10\. strand

11\. peak\_log2FC

12\. peak\_padj



\## DiffBind Results



Required columns for the correlation workflow:



\- chr

\- start

\- stop

\- id



\## RNA-seq Results



Required columns:



\- gene\_name

\- log2FoldChange

\- padj



The correlation scripts expect tab-delimited input files,

including files with an .xls extension.



\## PEGS Results Workbook



The workbook should be located at:



data/pegs/pegs\_results.xlsx



Required worksheets:



\- P values

\- Common Genes

\- P values (TADs)

\- Common Genes (TADs)



The standard PEGS worksheets contain peak-set identifiers,

genomic intervals and gene-set columns.



The TAD worksheets contain peak-set identifiers and six

gene-set columns in the order expected by the TAD script.



\## TAD Data



The original PEGS workflow uses:



ENCFF164AGX\_tads\_unique.bed



\## Output Directories



| Directory | Description |

| --- | --- |

| results/enrichment/ | PEGS analysis outputs |

| results/correlations/ | Peak-gene correlation results |

| results/heatmaps/ | Generated heatmaps |



\## Data Availability



Access to the original research datasets is required to

reproduce the original scientific results.



The repository excludes original research data and generated

results through the .gitignore configuration.

