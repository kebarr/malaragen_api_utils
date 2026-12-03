#!/usr/bin/env bash

# Usage:
#   VCF_FILENAME="/path/to/output.vcf.gz" [REGION=...] [SAMPLE_ID=...] [DATASET=...]
#     [REPO_PATH=...] [REFERENCE_VCF=...] [SKIP_GENERATE=1] ./validate_vcf.sh
#
#   VCF_FILENAME   VCF to generate and validate; must end in .vcf.gz.
#   REGION         Region to generate and compare, same format as
#                  make_vcf_for_validation.py --region; commas are allowed.
#                  Default: 2R:2,400,000-2,500,000.
#   SAMPLE_ID      Sample to generate. Default: make_vcf_for_validation.py's
#                  (Ag3 only: VBS00256-4651STDY7017184). Must match REFERENCE_VCF.
#   DATASET        Passed to --dataset. Default: Ag3.
#   REPO_PATH      Passed to --repo-path (cache location). Default: the script's own
#                  default ($MALARIAGEN_REPO_PATH, else current directory).
#   REFERENCE_VCF  Downloaded ground-truth VCF. When generating, taken from the
#                  'Reference VCF: <path>' line make_vcf_for_validation.py prints last
#                  (it downloads the file next to VCF_FILENAME if missing).
#                  Required with SKIP_GENERATE=1.
#   SKIP_GENERATE  Set to 1 to use an existing VCF_FILENAME instead of generating it.
#
# Examples:
#   VCF_FILENAME=out.vcf.gz REGION="2R:2,400,000-2,500,000" ./validate_vcf.sh
#   VCF_FILENAME=out.vcf.gz REGION="3R:28,000,000-28,100,000" \
#     REFERENCE_VCF=VBS00256-4651STDY7017184.vcf.gz SKIP_GENERATE=1 ./validate_vcf.sh

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MAKE_VCF_SCRIPT="${SCRIPT_DIR}/vcf_update_testing/make_vcf_for_validation.py"

LOG_DIR="${VALIDATION_RUN_NAME}/${VCF_FILENAME%.vcf.gz}_validation_logs}"
RUN_TIMESTAMP=$(date '+%Y%m%d_%H%M%S')
RUN_NAME="${VCF_FILENAME##*/}"
RUN_NAME="${RUN_NAME%.vcf.gz}"
mkdir -p "${RUN_NAME}/${LOG_DIR}"

cd "${RUN_NAME}"
CHECK_LOG="${LOG_DIR}/${RUN_NAME}_validation_${RUN_TIMESTAMP}.log"
PYTHON_RESOURCE_LOG="${LOG_DIR}/${RUN_NAME}_python_resources_${RUN_TIMESTAMP}.txt"
PYTHON_STDOUT_LOG="${LOG_DIR}/${RUN_NAME}_python_stdout_${RUN_TIMESTAMP}.txt"
# bcftools does not accept thousands separators
REGION="${REGION:-2R:2,400,000-2,500,000}"
REGION="${REGION//,/}"
REGION_CHROM="${REGION%%:*}"
# Filename-safe form, e.g. 2R_2400000-2500000
REGION_TAG="${REGION//:/_}"

# Save all subsequent stdout and stderr from the checks to the run log,
# while also displaying it in the terminal.
exec > >(tee -a "$CHECK_LOG") 2>&1

: "${VCF_FILENAME:?Set VCF_FILENAME to the input VCF path}"
echo "Validation started: $(date)"
echo "Input VCF: $VCF_FILENAME"
echo "Region: ${REGION}"
echo "Python resource measurements: $PYTHON_RESOURCE_LOG"
conda init
source activate base
conda activate malariagen

if [ "${SKIP_GENERATE:-0}" = "1" ]; then
    [ -f "$VCF_FILENAME" ] || { echo "SKIP_GENERATE=1 but $VCF_FILENAME does not exist."; exit 1; }
    echo "Skipping generation, using existing $VCF_FILENAME"
else
    echo
    echo "========== Generate VCF from SNP calls =========="
    MAKE_VCF_ARGS=("$VCF_FILENAME" --region "$REGION" --dataset "${DATASET:-Ag3}")
    [ -n "${SAMPLE_ID:-}" ] && MAKE_VCF_ARGS+=(--sample-id "$SAMPLE_ID")
    [ -n "${REPO_PATH:-}" ] && MAKE_VCF_ARGS+=(--repo-path "$REPO_PATH")
    echo "Running: python3 $MAKE_VCF_SCRIPT ${MAKE_VCF_ARGS[*]}"
    /usr/bin/time -l -o "$PYTHON_RESOURCE_LOG" \
        python3 "$MAKE_VCF_SCRIPT" "${MAKE_VCF_ARGS[@]}" | tee "$PYTHON_STDOUT_LOG"
    status=${PIPESTATUS[0]}
    if [ "$status" -eq 0 ]; then
        echo "Python script completed successfully."
        # Reference path comes from the script's final "Reference VCF: <path>" line
        PARSED_REFERENCE_VCF=$(grep '^Reference VCF: ' "$PYTHON_STDOUT_LOG" | tail -1 | sed 's/^Reference VCF: //')
        if [ -z "$PARSED_REFERENCE_VCF" ]; then
            echo "Could not find 'Reference VCF:' line in $PYTHON_STDOUT_LOG."
            exit 1
        fi
        if [ -n "${REFERENCE_VCF:-}" ] && [ "$REFERENCE_VCF" != "$PARSED_REFERENCE_VCF" ]; then
            echo "Overriding REFERENCE_VCF=$REFERENCE_VCF with the script's output."
        fi
        REFERENCE_VCF="$PARSED_REFERENCE_VCF"
    else
        echo "Python script failed with exit status $status."
        echo "See $PYTHON_RESOURCE_LOG for elapsed time, CPU time, and peak memory."
        exit "$status"
    fi
    echo "Python resource measurements (macOS /usr/bin/time -l):"
    cat "$PYTHON_RESOURCE_LOG"
fi

: "${REFERENCE_VCF:?Set REFERENCE_VCF when SKIP_GENERATE=1}"
[ -f "$REFERENCE_VCF" ] || { echo "Reference VCF $REFERENCE_VCF does not exist."; exit 1; }
REFERENCE_PREFIX="${REFERENCE_VCF%.vcf.gz}"
REF_SUBSET="${REFERENCE_PREFIX}_${REGION_TAG}"
echo "Reference VCF: ${REFERENCE_VCF}"

echo
echo "========== Remaining VCF validation checks =========="

# -r needs an index on the reference
if [ ! -f "${REFERENCE_VCF}.csi" ] && [ ! -f "${REFERENCE_VCF}.tbi" ]; then
    bcftools index "${REFERENCE_VCF}"
fi

bcftools view -r "${REGION}" \
  "${REFERENCE_VCF}" \
  -Oz -o "${REF_SUBSET}.vcf.gz"

bcftools index -f "${REF_SUBSET}.vcf.gz"

# total number of unique positions, indicating that several sites have two or more alternate alleles
echo "Total unique positions in VCF: $(bcftools view -v snps ${VCF_FILENAME} | grep -v "^#" | cut -f2 | sort -u | wc -l)" >> ${LOG_DIR}/${RUN_NAME}_validation_${RUN_TIMESTAMP}.log
echo "Total unique positions in reference: $(bcftools view -v snps ${REF_SUBSET}.vcf.gz | grep -v "^#" | cut -f2 | sort -u | wc -l)" >> ${LOG_DIR}/${RUN_NAME}_validation_${RUN_TIMESTAMP}.log

bcftools view -e 'F_PASS(GT="ref") == 1' ${VCF_FILENAME} -o ${VCF_FILENAME%.vcf.gz}_homozygous_removed.vcf.gz
bcftools view -e 'F_PASS(GT="ref") == 1' ${REF_SUBSET}.vcf.gz -o ${REF_SUBSET}_homozygous_removed.vcf.gz 

bcftools sort -O z -o ${VCF_FILENAME%.vcf.gz}_homozygous_removed.sorted.vcf.gz ${VCF_FILENAME%.vcf.gz}_homozygous_removed.vcf.gz
bcftools sort -O z -o ${REF_SUBSET}_homozygous_removed.sorted.vcf.gz ${REF_SUBSET}_homozygous_removed.vcf.gz

bcftools index ${VCF_FILENAME%.vcf.gz}_homozygous_removed.sorted.vcf.gz
bcftools index ${REF_SUBSET}_homozygous_removed.sorted.vcf.gz

echo "Total unique positions in reference (homozygous removed): $(bcftools view -v snps ${REF_SUBSET}_homozygous_removed.sorted.vcf.gz | grep -v "^#" | cut -f2 | sort -u | wc -l)" >> ${LOG_DIR}/${RUN_NAME}_validation_${RUN_TIMESTAMP}.log
echo "Total unique positions in VCF (homozygous removed): $(bcftools view -v snps ${VCF_FILENAME%.vcf.gz}_homozygous_removed.sorted.vcf.gz | grep -v "^#" | cut -f2 | sort -u | wc -l)" >> ${LOG_DIR}/${RUN_NAME}_validation_${RUN_TIMESTAMP}.log

mkdir ${LOG_DIR}/isec 
bcftools isec -p ${LOG_DIR}/isec ${REF_SUBSET}_homozygous_removed.sorted.vcf.gz ${VCF_FILENAME%.vcf.gz}_homozygous_removed.sorted.vcf.gz

echo "Intersecting records: $(wc -l ${LOG_DIR}/isec/0002.vcf)" >> ${LOG_DIR}/${RUN_NAME}_validation_${RUN_TIMESTAMP}.log
echo "Records in first file only: $(wc -l ${LOG_DIR}/isec/0000.vcf)" >> ${LOG_DIR}/${RUN_NAME}_validation_${RUN_TIMESTAMP}.log
echo "Records in second file only: $(wc -l ${LOG_DIR}/isec/0001.vcf)" >> ${LOG_DIR}/${RUN_NAME}_validation_${RUN_TIMESTAMP}.log


echo "Bedtools intersect: $(bedtools intersect -u -a ${REF_SUBSET}_homozygous_removed.sorted.vcf.gz -b ${VCF_FILENAME%.vcf.gz}_homozygous_removed.sorted.vcf.gz | wc -l)" >> ${LOG_DIR}/${RUN_NAME}_validation_${RUN_TIMESTAMP}.log

vcf-compare ${REF_SUBSET}_homozygous_removed.sorted.vcf.gz ${VCF_FILENAME%.vcf.gz}_homozygous_removed.sorted.vcf.gz >> ${LOG_DIR}/${RUN_NAME}_validation_${RUN_TIMESTAMP}_vcf_compare.log

# **2. Extract plain position lists** from all three files need (malariagen ALT set, reference ALT set, reference *all* positions regardless of genotype):

bcftools query -f '%POS\n' ${VCF_FILENAME%.vcf.gz}_homozygous_removed.sorted.vcf.gz | sort -n -u > ${VCF_FILENAME%.vcf.gz}_alt_pos_full.txt
bcftools query -f '%POS\n' ${REF_SUBSET}_homozygous_removed.sorted.vcf.gz | sort -n -u > reference_alt_pos_full.txt
bcftools query -f '%POS\n' ${REF_SUBSET}.vcf.gz | sort -n -u > reference_all_pos_full.txt
# **3. Isolate the "extra" ALT positions** (in malariagen's set, not in the reference's own ALT set):

comm -23 ${VCF_FILENAME%.vcf.gz}_alt_pos_full.txt reference_alt_pos_full.txt > extra_alt_pos_full.txt
echo "Extra ALT positions: $(wc -l extra_alt_pos_full.txt)" >> ${LOG_DIR}/${RUN_NAME}_validation_${RUN_TIMESTAMP}.log

# **4. Split those into case 1 (absent from reference entirely) vs. case 2 (present in reference, just not as ALT):**

comm -23 extra_alt_pos_full.txt reference_all_pos_full.txt > ${LOG_DIR}/case1_absent_from_reference.txt
comm -12 extra_alt_pos_full.txt reference_all_pos_full.txt > ${LOG_DIR}/case2_present_as_nonalt.txt

echo "Case 1 positions: $(wc -l ${LOG_DIR}/case1_absent_from_reference.txt)" >> ${LOG_DIR}/${RUN_NAME}_validation_${RUN_TIMESTAMP}.log
echo "Case 2 positions: $(wc -l ${LOG_DIR}/case2_present_as_nonalt.txt)" >> ${LOG_DIR}/${RUN_NAME}_validation_${RUN_TIMESTAMP}.log

# Sanity check: `case1` + `case2` counts should sum to exactly the `extra_alt_pos.txt` count — a clean partition. If they don't, something's off with the position lists themselves (e.g. duplicate/overlapping records) rather than the underlying question, worth checking first.

# **5. If `case2` is non-trivial**, pull out a handful of those exact positions from both VCFs side by side to eyeball:

echo "Spot check regions:" >> ${LOG_DIR}/${RUN_NAME}_validation_${RUN_TIMESTAMP}.log
echo "${REGION_CHROM}\t$(head -20 ${LOG_DIR}/case2_present_as_nonalt.txt | awk '{print $1}' | paste -sd " " -)" >> ${LOG_DIR}/${RUN_NAME}_validation_${RUN_TIMESTAMP}.log

# CHROM<TAB>POS list for -R, from this run's case 2 positions
SPOT_CHECK_REGIONS="${LOG_DIR}/spot_check_regions.txt"
head -20 ${LOG_DIR}/case2_present_as_nonalt.txt | awk -v chrom="${REGION_CHROM}" '{print chrom"\t"$1}' > "${SPOT_CHECK_REGIONS}"

if [ -s "${SPOT_CHECK_REGIONS}" ]; then
    # -R needs an index on the input VCF
    if [ ! -f "${VCF_FILENAME}.csi" ] && [ ! -f "${VCF_FILENAME}.tbi" ]; then
        bcftools index "${VCF_FILENAME}"
    fi
    bcftools view -R "${SPOT_CHECK_REGIONS}" "${VCF_FILENAME}" | grep -v "^##"
    bcftools view -R "${SPOT_CHECK_REGIONS}" "${REF_SUBSET}.vcf.gz" | grep -v "^##"
else
    echo "No case 2 positions, skipping spot check."
fi

bcftools stats ${REF_SUBSET}_homozygous_removed.sorted.vcf.gz > ${LOG_DIR}/${RUN_NAME}_ref_bcftools_stats.txt
bcftools stats ${VCF_FILENAME%.vcf.gz}_homozygous_removed.sorted.vcf.gz > ${LOG_DIR}/${RUN_NAME}_python_output_bcftools_stats.txt

echo "SNP counts:" >> ${LOG_DIR}/${RUN_NAME}_validation_${RUN_TIMESTAMP}.log
bcftools view -v snps ${VCF_FILENAME%.vcf.gz}_homozygous_removed.sorted.vcf.gz  | grep -v "^#" | cut -f4,5 | sort | uniq -c | sort -k1rn >> ${LOG_DIR}/${RUN_NAME}_validation_${RUN_TIMESTAMP}.log
bcftools view -v snps ${REF_SUBSET}_homozygous_removed.sorted.vcf.gz   | grep -v "^#" | cut -f4,5 | sort | uniq -c | sort -k1rn >> ${LOG_DIR}/${RUN_NAME}_validation_${RUN_TIMESTAMP}.log