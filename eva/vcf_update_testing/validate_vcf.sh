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
#   INCLUDE_MISSING  Set to 1 to pass --include-missing (include_missing=True).
#                  With SKIP_GENERATE=1, set it to match how VCF_FILENAME was made, as
#                  the missing-call checks depend on it.
#
# Examples:
#   VCF_FILENAME=out.vcf.gz REGION="2R:2,400,000-2,500,000" ./validate_vcf.sh
#   VCF_FILENAME=out.vcf.gz REGION="3R:28,000,000-28,100,000" \
#     REFERENCE_VCF=VBS00256-4651STDY7017184.vcf.gz SKIP_GENERATE=1 ./validate_vcf.sh

# Change to the directory the scripts are in in a subshell
# Print that script and assigne to SCRIPT_DIR
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MAKE_VCF_SCRIPT="${SCRIPT_DIR}/make_vcf_for_validation.py"

LOG_DIR="${VCF_FILENAME%.vcf.gz}_validation_logs"
RUN_TIMESTAMP=$(date '+%Y%m%d_%H%M%S')
RUN_NAME="${VCF_FILENAME##*/}"
RUN_NAME="${RUN_NAME%.vcf.gz}"

echo "Running in directory ${RUN_NAME} with logs in ${LOG_DIR} (timestamp ${RUN_TIMESTAMP})"
mkdir -p "${RUN_NAME}/${LOG_DIR}"

if [ -f $VCF_FILENAME ]; then
   cp $VCF_FILENAME "${RUN_NAME}/"
fi

if [ -f $REFERENCE_VCF ]; then
   cp $REFERENCE_VCF "${RUN_NAME}/"
fi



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

COMPARISON_STATS_RESULTS="${RUN_NAME}_VCF_Comparison_${RUN_TIMESTAMP}.txt"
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
    [ "${INCLUDE_MISSING:-0}" = "1" ] && MAKE_VCF_ARGS+=(--include-missing)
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
    cat "${PYTHON_RESOURCE_LOG}"
fi

: "${REFERENCE_VCF:?Set REFERENCE_VCF when SKIP_GENERATE=1}"
[ -f "$REFERENCE_VCF" ] || { echo "Reference VCF $REFERENCE_VCF does not exist."; exit 1; }
REFERENCE_PREFIX="${REFERENCE_VCF%.vcf.gz}"
REF_SUBSET="${REFERENCE_PREFIX}_${REGION_TAG}"
echo "Reference VCF: ${REFERENCE_VCF}" | tee -a ${COMPARISON_STATS_RESULTS}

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


echo "Comparing numbers of unique sites in VCF" >> ${COMPARISON_STATS_RESULTS}
echo "may vary slightly due to differences in SNP calling over time" >> ${COMPARISON_STATS_RESULTS}
# total number of unique positions, indicating that several sites have two or more alternate alleles
echo "Total unique positions in VCF: $(bcftools view -v snps ${VCF_FILENAME} | grep -v "^#" | cut -f2 | sort -u | wc -l)" >> ${COMPARISON_STATS_RESULTS}
echo "Total unique positions in reference (subsetted to region): $(bcftools view -v snps ${REF_SUBSET}.vcf.gz | grep -v "^#" | cut -f2 | sort -u | wc -l)" >> ${COMPARISON_STATS_RESULTS}

bcftools view -e 'F_PASS(GT="ref") == 1' ${VCF_FILENAME} -o ${VCF_FILENAME%.vcf.gz}_homozygous_removed.vcf.gz
bcftools view -e 'F_PASS(GT="ref") == 1' ${REF_SUBSET}.vcf.gz -o ${REF_SUBSET}_homozygous_removed.vcf.gz 

bcftools sort -O z -o ${VCF_FILENAME%.vcf.gz}_homozygous_removed.sorted.vcf.gz ${VCF_FILENAME%.vcf.gz}_homozygous_removed.vcf.gz
bcftools sort -O z -o ${REF_SUBSET}_homozygous_removed.sorted.vcf.gz ${REF_SUBSET}_homozygous_removed.vcf.gz

bcftools index ${VCF_FILENAME%.vcf.gz}_homozygous_removed.sorted.vcf.gz
bcftools index ${REF_SUBSET}_homozygous_removed.sorted.vcf.gz
 
echo "Total unique positions in reference (homozygous removed, subsetted to region): $(bcftools view -v snps ${REF_SUBSET}_homozygous_removed.sorted.vcf.gz | grep -v "^#" | cut -f2 | sort -u | wc -l)" >> ${COMPARISON_STATS_RESULTS}
echo "Total unique positions in VCF (homozygous removed, should be same as before): $(bcftools view -v snps ${VCF_FILENAME%.vcf.gz}_homozygous_removed.sorted.vcf.gz | grep -v "^#" | cut -f2 | sort -u | wc -l)" >> ${COMPARISON_STATS_RESULTS}

# Clear any previous run's isec output
rm -rf ${LOG_DIR}/isec
mkdir -p ${LOG_DIR}/isec
bcftools isec -p ${LOG_DIR}/isec ${REF_SUBSET}_homozygous_removed.sorted.vcf.gz ${VCF_FILENAME%.vcf.gz}_homozygous_removed.sorted.vcf.gz


echo "Intersecting records according to bcftools isec: $(wc -l ${LOG_DIR}/isec/0002.vcf)" >> ${COMPARISON_STATS_RESULTS}
echo "Records in first file only: $(wc -l ${LOG_DIR}/isec/0000.vcf)" >> ${COMPARISON_STATS_RESULTS}
echo "Records in second file only: $(wc -l ${LOG_DIR}/isec/0001.vcf)" >> ${COMPARISON_STATS_RESULTS}

echo "Bedtools intersect: $(bedtools intersect -u -a ${REF_SUBSET}_homozygous_removed.sorted.vcf.gz -b ${VCF_FILENAME%.vcf.gz}_homozygous_removed.sorted.vcf.gz | wc -l)" >> ${COMPARISON_STATS_RESULTS}

vcf-compare ${REF_SUBSET}_homozygous_removed.sorted.vcf.gz ${VCF_FILENAME%.vcf.gz}_homozygous_removed.sorted.vcf.gz >> ${LOG_DIR}/${RUN_NAME}_validation_${RUN_TIMESTAMP}_vcf_compare.log

# Missing calls. With include_missing falsy, to_vcf only keeps sites with a non-ref allele,
# so no fully missing (./.) record should be written; half-missing (./1) can still appear.
# POS of fully missing (./.) calls; bcftools GT="mis" also matches ./1, so match the text
full_missing_pos() {
    bcftools query -f '%POS\t[%GT]\n' "$1" | awk -F'\t' '$2 ~ /^\.[\/|]\.$/ {print $1}' | sort -u  # comm needs text order
}
full_missing_pos "${VCF_FILENAME}" > ${LOG_DIR}/output_missing_pos.txt
full_missing_pos "${REF_SUBSET}.vcf.gz" > ${LOG_DIR}/reference_missing_pos.txt
N_FULL_MISSING=$(wc -l < ${LOG_DIR}/output_missing_pos.txt | tr -d ' ')
N_REF_MISSING=$(wc -l < ${LOG_DIR}/reference_missing_pos.txt | tr -d ' ')
N_HALF_MISSING=$(bcftools query -f '[%GT]\n' "${VCF_FILENAME}" | grep -c '^\.[/|][0-9]\|^[0-9][/|]\.$')
echo "Missing calls (DONT_INCLUDE_MISSING=${DONT_INCLUDE_MISSING:-0}):" >> ${COMPARISON_STATS_RESULTS}
echo "Fully missing records in VCF: ${N_FULL_MISSING}" >> ${COMPARISON_STATS_RESULTS}
echo "Half-missing records in VCF: ${N_HALF_MISSING}" >> ${COMPARISON_STATS_RESULTS}
echo "Fully missing records in reference (subsetted to region): ${N_REF_MISSING}" >> ${COMPARISON_STATS_RESULTS}
echo "Missing in both: $(comm -12 ${LOG_DIR}/output_missing_pos.txt ${LOG_DIR}/reference_missing_pos.txt | wc -l | tr -d ' ')" >> ${COMPARISON_STATS_RESULTS}
echo "Missing in VCF only: $(comm -23 ${LOG_DIR}/output_missing_pos.txt ${LOG_DIR}/reference_missing_pos.txt | wc -l | tr -d ' ')" >> ${COMPARISON_STATS_RESULTS}
if [ "${DONT_INCLUDE_MISSING:-0}" = "1" ]; then
    [ "$N_FULL_MISSING" -eq 0 ] && RESULT=PASS || RESULT=FAIL
    echo "${RESULT}: no fully missing records expected with include_missing=None" >> ${COMPARISON_STATS_RESULTS}
else
    [ "$N_FULL_MISSING" -gt 0 ] && RESULT=PASS || RESULT=WARN
    echo "${RESULT}: fully missing records expected with include_missing=True (WARN = none in region, so untested)" >> ${COMPARISON_STATS_RESULTS}
fi

# **2. Extract plain position lists** from all three files need (malariagen ALT set, reference ALT set, reference *all* positions regardless of genotype):

bcftools query -f '%POS\n' ${VCF_FILENAME%.vcf.gz}_homozygous_removed.sorted.vcf.gz | sort -n -u > ${VCF_FILENAME%.vcf.gz}_alt_pos_full.txt
bcftools query -f '%POS\n' ${REF_SUBSET}_homozygous_removed.sorted.vcf.gz | sort -n -u > reference_alt_pos_full.txt
bcftools query -f '%POS\n' ${REF_SUBSET}.vcf.gz | sort -n -u > reference_all_pos_full.txt
# **3. Isolate the "extra" ALT positions** (in malariagen's set, not in the reference's own ALT set):

comm -23 ${VCF_FILENAME%.vcf.gz}_alt_pos_full.txt reference_alt_pos_full.txt > extra_alt_pos_full.txt
echo "Extra ALT positions: $(wc -l extra_alt_pos_full.txt)" >> ${COMPARISON_STATS_RESULTS}

# **4. Split those into case 1 (absent from reference entirely) vs. case 2 (present in reference, just not as ALT):**

comm -23 extra_alt_pos_full.txt reference_all_pos_full.txt > ${LOG_DIR}/case1_absent_from_reference.txt
comm -12 extra_alt_pos_full.txt reference_all_pos_full.txt > ${LOG_DIR}/case2_present_as_nonalt.txt

echo "Case 1 positions, present in output VCF but absent from reference VCF $(wc -l ${LOG_DIR}/case1_absent_from_reference.txt)" >> ${COMPARISON_STATS_RESULTS}
echo "Case 2 positions, present in reference VCF (homozygous removed, subsetted to region) but not as ALT: $(wc -l ${LOG_DIR}/case2_present_as_nonalt.txt)" >> ${COMPARISON_STATS_RESULTS}

# Sanity check: `case1` + `case2` counts should sum to exactly the `extra_alt_pos.txt` count — a clean partition. If they don't, something's off with the position lists themselves (e.g. duplicate/overlapping records) rather than the underlying question, worth checking first.

# **5. If `case2` is non-trivial**, pull out a handful of those exact positions from both VCFs side by side to eyeball:

# CHROM<TAB>POS list for -R, from this run's case 2 positions
SPOT_CHECK_REGIONS="${LOG_DIR}/spot_check_regions.txt"
head -20 ${LOG_DIR}/case2_present_as_nonalt.txt | awk -v chrom="${REGION_CHROM}" '{print chrom"\t"$1}' > "${SPOT_CHECK_REGIONS}"

{
printf '\nSpot check of case 2 positions (first 20)\n'
printf 'These are sites where the output VCF has a non-ref call but the reference VCF\n'
printf 'calls the sample homozygous reference (0/0) or missing (./.) at the same site.\n'
printf 'What to look for, per row:\n'
printf '  - REF/ALT differ between the files: allele order or mapping bug in the export.\n'
printf '  - ref_GT 0/0 with low ref_GQ or ref_DP, or ref_AD showing reads for an ALT:\n'
printf '    weak evidence, so a different call over time is plausible, not a bug.\n'
printf '  - ref_GT 0/0 with high ref_GQ and ref_AD all on REF: the output call is\n'
printf '    contradicted by confident evidence, so check the genotype export.\n'
printf '  - ref_GT ./. : no call in the reference, so the output call cannot be checked.\n'
printf '  - ref_MQ low (e.g. < 30): poorly mapped site, calls there are unreliable.\n'
printf 'ref_AD order is REF then each ALT, as listed in ref_ALT.\n\n'
} >> ${COMPARISON_STATS_RESULTS}

if [ -s "${SPOT_CHECK_REGIONS}" ]; then
    # -R needs an index; always rebuild, as a regenerated VCF leaves a stale one behind
    bcftools index -f "${VCF_FILENAME}"
    # Only the columns that bear on the call; QUAL, FILTER, ID, PL etc. dropped
    bcftools query -R "${SPOT_CHECK_REGIONS}" -f '%POS\t%REF\t%ALT\t[%GT]\n' "${VCF_FILENAME}" \
        | sort -k1,1 > ${LOG_DIR}/spot_check_output.txt
    bcftools query -R "${SPOT_CHECK_REGIONS}" -f '%POS\t%REF\t%ALT\t[%GT]\t[%AD]\t[%DP]\t[%GQ]\t%INFO/MQ\n' "${REF_SUBSET}.vcf.gz" \
        | sort -k1,1 > ${LOG_DIR}/spot_check_reference.txt
    # Side by side on POS (join needs text order, hence sort -k1,1 above)
    {
        printf 'POS\tout_REF\tout_ALT\tout_GT\tref_REF\tref_ALT\tref_GT\tref_AD\tref_DP\tref_GQ\tref_MQ\n'
        join -t $'\t' ${LOG_DIR}/spot_check_output.txt ${LOG_DIR}/spot_check_reference.txt | sort -n -k1,1
    } | column -t -s $'\t' >> ${COMPARISON_STATS_RESULTS}
else
    echo "No case 2 positions, so nothing to spot check." >> ${COMPARISON_STATS_RESULTS}
fi

echo "" >> ${COMPARISON_STATS_RESULTS}
echo "bcftools stats for reference VCF (homozygous removed, subsetted to region):" >> ${COMPARISON_STATS_RESULTS}
bcftools stats ${REF_SUBSET}_homozygous_removed.sorted.vcf.gz > ${LOG_DIR}/${RUN_NAME}_ref_bcftools_stats.txt
echo "bcftools stats for output VCF" >> ${COMPARISON_STATS_RESULTS}
bcftools stats ${VCF_FILENAME%.vcf.gz}_homozygous_removed.sorted.vcf.gz > ${LOG_DIR}/${RUN_NAME}_python_output_bcftools_stats.txt

echo "SNP counts for ${VCF_FILENAME%.vcf.gz}:" >> ${COMPARISON_STATS_RESULTS}
echo "Count  REF  ALT" >> ${COMPARISON_STATS_RESULTS}
bcftools view -v snps ${VCF_FILENAME%.vcf.gz}_homozygous_removed.sorted.vcf.gz  | grep -v "^#" | cut -f4,5 | sort | uniq -c | sort -k1rn >> ${COMPARISON_STATS_RESULTS}
echo "SNP counts for in reference VCF (homozygous removed, subsetted to region):" >> ${COMPARISON_STATS_RESULTS}
echo "Count  REF  ALT" >> ${COMPARISON_STATS_RESULTS}
bcftools view -v snps ${REF_SUBSET}_homozygous_removed.sorted.vcf.gz   | grep -v "^#" | cut -f4,5 | sort | uniq -c | sort -k1rn >> ${COMPARISON_STATS_RESULTS}