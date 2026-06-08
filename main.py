import os
import logging
import argparse

import vcf
import gffutils

from Bio.Seq import Seq, MutableSeq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO

import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

# info logger
info_logger = logging.getLogger('Info Logger')
info_logger.setLevel(logging.INFO)

# error logger
error_logger = logging.getLogger('Error Logger')
error_logger.setLevel(logging.ERROR)

# file handler
fh = logging.FileHandler('FileHandling.log')
fh.setLevel(logging.INFO)

# stream handler
sh = logging.StreamHandler()
sh.setLevel(logging.ERROR)

formatter = logging.Formatter('%(levelname)s-%(asctime)s-%(message)s')
fh.setFormatter(formatter)
sh.setFormatter(formatter)

info_logger.addHandler(fh)
error_logger.addHandler(sh)


# Non coding variants
def write_non_coding_variant(record, out_table):
    out_table.write("{}\t{}\t{}\t{}\tNon-coding\tNA\tNA\tNA\tNA\n".format(record.CHROM,record.POS,record.REF,record.ALT[0]))

def map_variant_to_cds(children_CDSs, parent, record_pos, fasta_file):
    '''
    The VCF POS is a genomic position (counts from the start of the chromosome).
    But translation happens on the CDS-only sequence (all CDS blocks concantenated together).
    The genomic position is required to be converted into a position inside the concatenated CDS string (seq).

    offset = total length of CDS blocks before the CDS block containing the variant
    inside = how far the variant is into the current CDS block
    cds_position = offset + inside
    '''
    seq = ''
    offset = 0
    cds_position = None

    for cds in children_CDSs:
        cds_start = cds.start
        cds_end = cds.end

        cds_sequence = cds.sequence(fasta_file, use_strand=True)
        seq += cds_sequence

        # plus 1 because GFF coordinates are inclusive
        cds_length = cds_end - cds_start + 1

        if cds_start <= record_pos <= cds_end:
            if parent.strand == '+':
                inside = record_pos - cds_start + 1
            else:
                inside = cds_end - record_pos + 1

            cds_position = inside + offset
            break
        else:
            offset += cds_length

    return seq, cds_position

def classify_coding_variant(record, parent, seq, cds_position):
    '''
    Amino Acid Mapping
    After obtaining variant location, find the location of amino acid.
    '''
    amino_acid_index = (cds_position - 1) // 3
    codon_start = amino_acid_index * 3
    ref_codon = seq[codon_start:codon_start + 3]

    if len(ref_codon) != 3:
        return None

    if len(record.REF) != 1 or len(record.ALT) == 0 or len(str(record.ALT[0])) != 1:
        return None
    '''
    record.ALT contains the alternative allele(s) (the mutated base(s)) observed in the variant.
    Example VCF row:
        REF = A
        ALT = G
    Meaning the reference genome has A, but some sample(s) have a mutation to G.
    '''
    alt_base = str(record.ALT[0])
    if parent.strand == '-':
        alt_base = str(Seq(alt_base).complement())
    
    '''
    Need to find which base within the codon is affected from indexes 0 to 2.
    A codon has 3 bases telling whether the mutation is in the 1st, 2nd, or 3rd base of that codon.

    '''
    codon_offset = (cds_position - 1) % 3
    mutable_codon = MutableSeq(ref_codon)
    mutable_codon[codon_offset] = alt_base # replace the mutated base at the correct codon position.
    alt_codon = Seq(str(mutable_codon)) # rebuild the mutated codon as a string

    ref_aa = str(Seq(ref_codon).translate())
    alt_aa = str(alt_codon.translate())

    protein_location = amino_acid_index + 1

    if ref_aa == alt_aa:
        return ("Synonymous", parent.id, protein_location, ref_aa, "NA")
    else:
        return ("Non-synonymous", parent.id, protein_location, ref_aa, alt_aa)

# ///////// Parser
parser = argparse.ArgumentParser(description="Classify SNPs as non-coding, synonymous, or non-synonymous")
parser.add_argument("--vcf", required=True, help="Input VCF file (gzipped)")
parser.add_argument("--gff", required=True, help="GFF annotation file")
parser.add_argument("--db", required=True, help="GFFutils database file")
parser.add_argument("--fasta", required=True, help="Reference genome FASTA file")

args = parser.parse_args()
test_vcf = args.vcf
gff_file = args.gff
db_file = args.db
fasta_file = args.fasta

# create database from gff file
if not os.path.isfile(db_file):
    info_logger.info('Creating database {}...'.format(db_file))
    db = gffutils.create_db(gff_file,dbfn=db_file,force=True,keep_order=True)
else:
    try:
        info_logger.info('Accessing database {}...'.format(db_file))
        db = gffutils.FeatureDB(db_file,keep_order=True)
    except ValueError:
        error_logger.error('Database file {} does not exist.'.format(db_file))
        raise SystemExit(1)

out_table = open("variant.tsv", "w")
out_table.write("CHROM\tPOS\tREF\tALT\tType\tTranscript\tProtein Location\tRef AA\tAlt AA\n")

vcfReader = vcf.Reader(filename=test_vcf)
non_coding_count = 0
synonymous_count = 0
nonsynonymous_count = 0
lowQualRecords = 0 #count for records with QUAL<=20
totalRecords = 0
filteredRecords = 0

'''
Main processing loop:
Filter variants by quality (QUAL > 20).
Identify whether each variant is coding or non-coding.
For coding variants, map genomic position to CDS space.
Convert CDS position to codon and amino acid.
Classify variants as synonymous or non-synonymous.
Write results to output table and update summary counts.
'''
for record in vcfReader:
    totalRecords += 1

    # Step 1: Quality filtering
    if record.QUAL is None or record.QUAL <= 20:
        lowQualRecords += 1
        info_logger.info(
            'The QUAL of {0} is {1} ,less than 20.'.format(record.CHROM, record.QUAL))
        continue

    filteredRecords += 1

    # Step 2: Check whether the variant overlaps any coding sequence (CDS)
    cds_regions = list(db.region(seqid=record.CHROM,start=record.POS,end=record.POS,featuretype='CDS'))

    '''It needs to ensure including non-coding ones'''
    # Step 3: If no CDS overlaps, classify variant as non-coding
    if len(cds_regions) == 0:
        non_coding_count += 1
        write_non_coding_variant(record, out_table)
        continue

    seen_transcripts = set()

    '''
    Step 4:
    For coding variants, determine which transcript(s) they affect.
    The genomic position is mapped into CDS space, then to codons
    and amino acids to assess protein-level impact.
    '''

    if len(cds_regions) == 0:
        non_coding_count += 1
        out_table.write(
            f"{record.CHROM}\t{record.POS}\t{record.REF}\t{record.ALT[0]}\t"
            f"Non-coding\tNA\tNA\tNA\tNA\n"
        )
        
    for cds in cds_regions:
        # A CDS may belong to one or more mRNA transcripts
        parents = list(db.parents(cds, featuretype='mRNA'))

        for parent in parents:
            # Ensure each transcript is processed only once per variant
            if parent.id in seen_transcripts:
                continue
            seen_transcripts.add(parent.id)

            # Retrieve all CDS blocks for this transcript in biological order
            children_CDSs = list(db.children(parent,featuretype='CDS',order_by='start',reverse=(parent.strand == '-')))

            '''Step 5
            Map the genomic variant position into the concatenated CDS sequence.
            This returns:
            seq: full CDS-only nucleotide sequence for the transcript
            cds_position: 1-based position of the variant within this CDS sequence
            '''
            seq, cds_position = map_variant_to_cds(children_CDSs,parent,record.POS,fasta_file)
            
            if cds_position is None:
                '''doctostring explaining why this function is needed and what is returned here'''
                non_coding_count += 1
                write_non_coding_variant(record, out_table)
                continue
            
            '''To check protein sequence is valid
            Step 6:
            Translate the full CDS to protein and perform a basic validity check.
            This does not affect classification; it is logged for quality control.
            '''
            # CDS sequences were trimmed to a length divisible by three prior to translation to avoid partial codons.
            trim_len = len(seq) - (len(seq) % 3)
            translated_seq = Seq(seq[:trim_len]).translate()
            try:
                assert translated_seq.startswith('M') and translated_seq.endswith('*') and translated_seq.count('*')==1
            except AssertionError:
                info_logger.info('The protein sequence {} is invalid.'.format(parent.id))

            '''
            Step 7:
            Classify the coding variant by comparing reference and altered amino acids.
            '''
            result = classify_coding_variant(record, parent, seq, cds_position)

            if result is None:
                continue

            variant_type, transcript, protein_loc, ref_aa, alt_aa = result

            '''Step 8 is to update category counts'''
            if variant_type == "Synonymous":
                synonymous_count += 1
            else:
                nonsynonymous_count += 1

            '''Step 9: Write final classification result to output table'''
            out_table.write(
                f"{record.CHROM}\t{record.POS}\t{record.REF}\t{record.ALT[0]}\t"
                f"{variant_type}\t{transcript}\t{protein_loc}\t{ref_aa}\t{alt_aa}\n"
            )     

            info_logger.info(f"Non-coding variants: {non_coding_count}")
            info_logger.info(f"Synonymous variants: {synonymous_count}")
            info_logger.info(f"Non-synonymous variants: {nonsynonymous_count}")

info_logger.info(f"VCF file: {test_vcf}")
info_logger.info(f"GFF file: {gff_file}")
info_logger.info(f"FASTA file: {fasta_file}")

info_logger.info(f"SNPs that did not pass QUAL filter: {lowQualRecords}")

info_logger.info("Output table file: variant.tsv")
info_logger.info("Barplot file: variant_barplot.png")


def create_bar_plot():
    summary_df = pd.DataFrame({
        "Category": ["Non-coding", "Synonymous", "Non-synonymous"],
        "Count": [non_coding_count, synonymous_count, nonsynonymous_count]
    })

    plt.figure(figsize=(6, 4))
    sns.barplot(data=summary_df, x="Category", y="Count")
    plt.title("Variant Classification (QUAL > 20)")
    plt.tight_layout()
    plt.savefig("variant_barplot.png")
    plt.close()

out_table.close()
create_bar_plot()