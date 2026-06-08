# GenomicAnnotator
A Python tool for genomic variant annotation and classification using VCF, GFF, and FASTA inputs

The processes are to 
- Read input files 
- Reconstruct coding sequences 
- Translate nucleotide sequences into protein sequences 
- Determine whether variants are located in coding regions, and generate output files

Work Flow Description

The script first reads single nucleotide polymorphisms (SNPs) from the input VCF file and followed by quality filtering, which is done to retain only variants with a QUAL score greater than 20. 

Filtered variants are then assessed to determine whether it overlaps a coding region (CDS) using genome annotations from the GFF file. Variants that do notoverlap any CDS are classified as non-coding. 

After determining coding regions, the genomic position of each variant is mapped into the corresponding coding sequence (CDS) space. The FASTA file is used to obtain the nucleotide sequences for variants located within coding regions. 

These nucleotide sequences are translated into amino acids, and the reference and altered amino acids are compared to determine whether the variant is synonymous (no amino acid change) or non- synonymous (amino acid change). 

Finally, all classified variants are written to a tab-separated value (TSV) output table, variant counts for each category are summarised, and a bar plot is generated to visualise the distribution of non-coding, synonymous, and non-synonymous variants.
