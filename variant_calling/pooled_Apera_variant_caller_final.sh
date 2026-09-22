#!/bin/bash

echo "        
Pool-Seq Variant Caller (Mutect2)
                       
Custom AnalyzeBAMs script for the detection of variants in 
multi-sample read pools using Mutect2 tumor-only joint calling.
Designed for the Apera spica-venti project in 2026.
    
"

# -------------------------------------------------------------------------
# Environment Configuration
# -------------------------------------------------------------------------
set -o errexit
set -o pipefail
set -o nounset

# -------------------------------------------------------------------------
# Parse Command-Line Flags
# -------------------------------------------------------------------------
if [[ ${1:-} == "help" || ${1:-} == "--help" || ${1:-} == "-h" || -z ${1:-} ]]; then
    echo "Usage: $0 -O <Output Prefix> -T <Threads> -P <Expected Pool Ploidy>"
    exit 1
fi

while getopts "O:T:P:" opt; do
      case $opt in 
        O) PREFIX=$OPTARG ;;
        T) THREADS=$OPTARG ;;
        P) PLOIDY=$OPTARG ;;
        *) echo "Usage: $0 -O <Output Prefix> -T <Threads> -P <Expected Pool Ploidy>"; exit 1 ;;
       esac
done

# Ensure all required arguments were provided before proceeding
if [[ -z "${PREFIX:-}" || -z "${THREADS:-}" || -z "${PLOIDY:-}" ]]; then
    echo "Error: Missing required arguments."
    echo "Usage: $0 -O <Output Prefix> -T <Threads> -P <Expected Pool Ploidy>"
    exit 1
fi

# Calculate the Mutect2 background allele fraction using the provided ploidy.
# E.g., if Ploidy is 60 (30 diploid plants), this calculates 1/60 = 0.01666667
AF_RESOURCE=$(awk "BEGIN {print 1/$PLOIDY}")

# -------------------------------------------------------------------------
# Directory & File Structure Setup
# -------------------------------------------------------------------------
mkdir -p $PREFIX/variants

REF_DB=$PREFIX/reference/final_reference_assembly.fa
SAMPLE_LIST=$PREFIX/samples.txt

# -------------------------------------------------------------------------
# Build BAM Array
# -------------------------------------------------------------------------

INPUT_BAMS=()
while read -r sample; do
    [[ -z "$sample" ]] && continue
    bam_file="$PREFIX/bams/${sample}_sorted_RG.bam"
    
    if [ -f "$bam_file" ]; then
        INPUT_BAMS+=("-I" "$bam_file")
    else
        echo "Warning: Expected BAM file not found: $bam_file"
    fi
done < "$SAMPLE_LIST"

# -------------------------------------------------------------------------
# Step 1: Joint Variant Calling with Mutect2
# -------------------------------------------------------------------------
# Feeds all BAMs to Mutect2
# Disables the duplicate read filter for amplicon compatibility.
# note for --af-of-alleles-not-in-resource, from the Mutect2 manual: 
# Starting with v4.0.4.0, GATK recommends the default setting of --af-of-alleles-not-in-resource, 
# which the tool dynamically adjusts for different modes. tumor-only calling sets the default to 5e-8, 
# tumor-normal calling sets it to 1e-6 and mitochondrial mode sets it to 4e-3. For previous versions, 
# the default was 0.001, the average heterozygosity of humans. For other organisms, change 
# --af-of-alleles-not-in-resource to 1/(ploidy*samples in resource).
# SO, for our samples, the --af-of-alleles-not-in-resource should be set to 1/(2*30)
#added -genotype-germline-sites TRUE so that germline sites are for sure called
#added --max-reads-per-alignment-start 0 to keep all reads as evidence, no matter depth
#added --minimum-mapping-quality 30 to ignore poorly mapped reads
/usr/local/src/gatk-4.6.1.0/gatk --java-options "-Xmx100g" Mutect2 \
    --disable-read-filter NotDuplicateReadFilter \
    --minimum-mapping-quality 30 \
    --max-reads-per-alignment-start 0 \
    --genotype-germline-sites true \
    --af-of-alleles-not-in-resource $AF_RESOURCE \
    -R $REF_DB \
    "${INPUT_BAMS[@]}" \
    -O $PREFIX/variants/raw_variants.vcf >> $PREFIX/ISSRseq_AnalyzeBAMs.log 2>&1

# -------------------------------------------------------------------------
# Step 2: Probabilistic Artifact Filtering
# -------------------------------------------------------------------------
/usr/local/src/gatk-4.6.1.0/gatk --java-options "-Xmx100g" FilterMutectCalls \
    -R $REF_DB \
    -V $PREFIX/variants/raw_variants.vcf \
    -O $PREFIX/variants/mutect2_artifacts_filtered.vcf >> $PREFIX/ISSRseq_AnalyzeBAMs.log 2>&1

# -------------------------------------------------------------------------
# Step 3: Retaining Population Variants & Applying Safe Filters
# -------------------------------------------------------------------------
# Retains the population germline variants
# added the "position" to rescue variants filtered due to percieved strand bias, which would 
# most likely be due to using amplicon sequencing
/usr/local/src/gatk-4.6.1.0/gatk --java-options "-Xmx100g" SelectVariants \
    -R $REF_DB \
    -V $PREFIX/variants/mutect2_artifacts_filtered.vcf \
    -O $PREFIX/variants/filtered_variants.vcf \
    --restrict-alleles-to ALL \
    --select-type-to-include SNP \
    --select-type-to-include INDEL \
    --select "vc.isNotFiltered() || vc.getFilters().contains('germline') || ( !vc.getFilters().contains('map_qual') && !vc.getFilters().contains('base_qual') && !vc.getFilters().contains('position') && !vc.getFilters().contains('slippage') && !vc.getFilters().contains('weak_evidence') )" >> $PREFIX/ISSRseq_AnalyzeBAMs.log 2>&1

# -------------------------------------------------------------------------
# Step 4: Extract Allele Frequencies to TSV
# -------------------------------------------------------------------------
# added total depth (DP) to the output
# added --show-filtered to ensure rescued non-PASS variants are extracted
# added -F FILTER to include which Mutect2 flags were triggered in the TSV
echo "Extracting Allele Frequencies (AF) to TSV..."
/usr/local/src/gatk-4.6.1.0/gatk --java-options "-Xmx100g" VariantsToTable \
    -V $PREFIX/variants/filtered_variants.vcf \
    -F CHROM -F POS -F REF -F ALT -F FILTER -GF AF -GF AD -GF DP \
    --show-filtered \
    -O $PREFIX/variants/pooled_population_allele_frequencies.tsv >> $PREFIX/ISSRseq_AnalyzeBAMs.log 2>&1
echo "Variant calling and TSV extraction complete."