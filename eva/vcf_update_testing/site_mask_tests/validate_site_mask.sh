#!/usr/bin/env bash
# Checks site-masked VCFs from snp_calls_to_vcf() against their unmasked versions.
# Run from anywhere; works on the VCFs next to this script, found by name:
#   <sample>_from_to_vcf.vcf.gz   unmasked output
#   <sample>_<mask>.vcf.gz        same region, written with site_mask=<mask>
#   <sample>.vcf.gz               downloaded pipeline VCF (optional, genotype check only)
# The pipeline VCFs carry no site-mask FILTER, so they cannot confirm the mask itself.

cd "$(dirname "${BASH_SOURCE[0]}")" || exit 1
WORK_DIR="site_mask_validation"
mkdir -p "$WORK_DIR"
LOG="${WORK_DIR}/site_mask_validation_$(date '+%Y%m%d_%H%M%S').log"
exec > >(tee -a "$LOG") 2>&1

FAILURES=0
check() {  # check <description> <observed> <expected>
    if [ "$2" = "$3" ]; then
        echo "  PASS  $1 ($2)"
    else
        echo "  FAIL  $1 (got $2, expected $3)"
        FAILURES=$((FAILURES + 1))
    fi
}

# CHROM POS REF ALT GT, with phasing ignored, for comparing records across files
records() {
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT]\n' "$@" | sed 's/|/\//'
}

for UNMASKED in *_from_to_vcf.vcf.gz; do
    SAMPLE="${UNMASKED%_from_to_vcf.vcf.gz}"
    REFERENCE="${SAMPLE}.vcf.gz"
    for MASKED in "${SAMPLE}"_*.vcf.gz; do
        [ "$MASKED" = "$UNMASKED" ] && continue
        MASK="${MASKED#"${SAMPLE}"_}"
        MASK="${MASK%.vcf.gz}"
        OUT="${WORK_DIR}/${SAMPLE}_${MASK}"
        mkdir -p "$OUT"

        echo
        echo "========== ${SAMPLE}, mask ${MASK} =========="

        # Sorted, indexed copies, as isec needs indexes
        for f in "$UNMASKED" "$MASKED"; do
            bcftools sort -Oz -o "${OUT}/${f}" "$f" 2>/dev/null
            bcftools index -f "${OUT}/${f}"
        done
        U="${OUT}/${UNMASKED}"
        M="${OUT}/${MASKED}"

        N_U=$(bcftools view -H "$U" | wc -l | tr -d ' ')
        N_M=$(bcftools view -H "$M" | wc -l | tr -d ' ')
        CHROM=$(bcftools query -f '%CHROM\n' "$U" | head -1)
        START=$(bcftools query -f '%POS\n' "$U" | head -1)
        END=$(bcftools query -f '%POS\n' "$U" | tail -1)
        echo "Region covered by unmasked output: ${CHROM}:${START}-${END}"
        echo "Records: ${N_U} unmasked, ${N_M} masked, $((N_U - N_M)) removed by mask"

        # 0000 = unmasked only (removed by mask), 0001 = masked only, 0002/0003 = shared
        bcftools isec -p "${OUT}/isec" "$U" "$M"
        N_REMOVED=$(grep -vc '^#' "${OUT}/isec/0000.vcf")
        N_MASKED_ONLY=$(grep -vc '^#' "${OUT}/isec/0001.vcf")
        N_SHARED=$(grep -vc '^#' "${OUT}/isec/0002.vcf")

        echo "Checks:"
        check "masked sites absent from unmasked output" "$N_MASKED_ONLY" 0
        check "shared + removed = unmasked records" "$((N_SHARED + N_REMOVED))" "$N_U"
        check "shared = masked records" "$N_SHARED" "$N_M"
        if [ "$N_REMOVED" -gt 0 ]; then
            echo "  PASS  mask removed at least one site (${N_REMOVED})"
        else
            echo "  WARN  mask removed nothing here, so this region does not test it"
        fi

        # Masking should only drop records, never alter the ones it keeps
        records "${OUT}/isec/0002.vcf" > "${OUT}/shared_unmasked.txt"
        records "${OUT}/isec/0003.vcf" > "${OUT}/shared_masked.txt"
        N_CHANGED=$(diff "${OUT}/shared_unmasked.txt" "${OUT}/shared_masked.txt" | grep -c '^<')
        check "kept records with changed REF/ALT/GT" "$N_CHANGED" 0

        # Removed sites as BED, so bedtools can confirm none survive in the masked output
        bcftools query -f '%CHROM\t%POS0\t%END\n' "${OUT}/isec/0000.vcf" > "${OUT}/removed_sites.bed"
        N_SURVIVING=$(bedtools intersect -u -a "$M" -b "${OUT}/removed_sites.bed" | wc -l | tr -d ' ')
        check "masked records overlapping removed sites (bedtools)" "$N_SURVIVING" 0
        # Runs of removed sites within 100 bp; masks usually drop contiguous stretches
        echo "Removed sites merged within 100 bp: $(bedtools merge -d 100 -i "${OUT}/removed_sites.bed" | wc -l | tr -d ' ') blocks"
        echo "First removed positions: $(cut -f3 "${OUT}/removed_sites.bed" | head -10 | paste -sd ' ' -)"

        # Genotypes against the pipeline VCF; informational, as its site list differs
        if [ -f "$REFERENCE" ]; then
            if [ ! -f "${REFERENCE}.csi" ] && [ ! -f "${REFERENCE}.tbi" ]; then
                echo "Indexing ${REFERENCE} (one-off, can take several minutes)..."
                bcftools index "$REFERENCE"
            fi
            # Non-ref, called sites only, to match what snp_calls_to_vcf writes here
            bcftools view -r "${CHROM}:${START}-${END}" -e 'GT="ref" || GT="mis"' "$REFERENCE" \
                -Oz -o "${OUT}/reference_region.vcf.gz"
            bcftools index -f "${OUT}/reference_region.vcf.gz"
            records "${OUT}/reference_region.vcf.gz" | sort > "${OUT}/reference_records.txt"

            echo "Against ${REFERENCE} (${CHROM}:${START}-${END}, non-ref sites):"
            for label in unmasked masked; do
                [ "$label" = unmasked ] && f="$U" || f="$M"
                records "$f" | sort > "${OUT}/${label}_records.txt"
                N_REF=$(wc -l < "${OUT}/reference_records.txt" | tr -d ' ')
                N_SAME=$(comm -12 "${OUT}/${label}_records.txt" "${OUT}/reference_records.txt" | wc -l | tr -d ' ')
                N_OUT=$(wc -l < "${OUT}/${label}_records.txt" | tr -d ' ')
                echo "  ${label}: ${N_SAME} of ${N_OUT} records match reference exactly; reference has ${N_REF}"
            done
            # Sites in both by position but differing in alleles or genotype
            join -t $'\t' -j1 \
                <(awk -F'\t' '{print $1":"$2"\t"$3"\t"$4"\t"$5}' "${OUT}/unmasked_records.txt" | sort) \
                <(awk -F'\t' '{print $1":"$2"\t"$3"\t"$4"\t"$5}' "${OUT}/reference_records.txt" | sort) \
                | awk -F'\t' '$2!=$5 || $3!=$6 || $4!=$7' > "${OUT}/genotype_mismatches.txt"
            check "unmasked genotypes differing from reference at shared positions" \
                "$(wc -l < "${OUT}/genotype_mismatches.txt" | tr -d ' ')" 0
        else
            echo "No ${REFERENCE}, skipping reference genotype check."
        fi
    done
done

echo
echo "Done: ${FAILURES} failed check(s). Log: ${LOG}"
exit $(( FAILURES > 0 ))
