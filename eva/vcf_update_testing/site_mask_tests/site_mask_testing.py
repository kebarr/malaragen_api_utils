import gzip
import numpy as np
from pathlib import Path
import malariagen_data

ag3 = malariagen_data.Ag3(
    "simplecache::gs://vo_agam_release_master_us_central1",
    simplecache=dict(cache_storage="~/malariagen-data-python/gcs_cache"),
    results_cache="~/malariagen-data-python/results_cache",
    )

sample_id=ag3.sample_metadata(sample_sets="3.5").iloc[0]["sample_id"]

region = "2RL:2,440,000-2,445,000"
site_mask = "gamb_colu_arab"

local_vcf_path = Path(f"{sample_id}_from_to_vcf.vcf.gz")
local_vcf_path_site_mask = Path(f"{sample_id}_{site_mask}.vcf.gz")
local_vcf_path.parent.mkdir(parents=True, exist_ok=True)

ag3.snp_calls_to_vcf(
    output_path=str(local_vcf_path),
    region=region,
    sample_id=sample_id,
    overwrite=True,
)

ag3.snp_calls_to_vcf(
    output_path=str(local_vcf_path_site_mask),
    region=region,
    site_mask=site_mask,
    sample_id=sample_id,
    overwrite=True,
)


def vcf_positions(path):
    with gzip.open(path, "rt") as f:
        return {int(line.split("\t")[1]) for line in f if not line.startswith("#")}

unmasked = vcf_positions(local_vcf_path)
masked = vcf_positions(local_vcf_path_site_mask)
removed = sorted(unmasked - masked)

pos = ag3.snp_sites(region="2RL:2,440,000-2,445,000", field="POS").compute()
fp = ag3.site_filters(region="2RL:2,440,000-2,445,000", mask="gamb_colu_arab").compute()
fp[pos == 2_412_345] 

# 1. Does the mask remove any sites in this region at all?
pos = ag3.snp_sites(region=region, field="POS").compute()
fp = ag3.site_filters(region=region, mask=site_mask).compute()
print(f"{(~fp).sum()} of {len(fp)} sites in the region fail the mask ({(~fp).mean():.1%})")

# 2. How many of the sample's variant sites did the mask remove?
print(f"VCF sites: {len(unmasked)} unmasked, {len(masked)} masked, {len(removed)} removed")

# 3. Check them against the filter itself.
pass_at = dict(zip(pos.tolist(), fp.tolist()))
print("removed sites that pass the mask (should be none):", [p for p in removed if pass_at[p]])
print("kept sites that fail the mask (should be none):", [p for p in masked if not pass_at[p]])
print("example removed positions:", removed[:5])

# 661 of 5001 sites in the region fail the mask (13.2%)
# VCF sites: 114 unmasked, 52 masked, 62 removed
# removed sites that pass the mask (should be none): []
# kept sites that fail the mask (should be none): []
# example removed positions: [2440042, 2440107, 2440109, 2440482, 2440693]


sample_id=ag3.sample_metadata(sample_sets="3.6").iloc[0]["sample_id"]
region="2L:2,422,600-2,472,700"

local_vcf_path = Path(f"{sample_id}_from_to_vcf.vcf.gz")
local_vcf_path_site_mask = Path(f"{sample_id}_{site_mask}.vcf.gz")
local_vcf_path.parent.mkdir(parents=True, exist_ok=True)

ag3.snp_calls_to_vcf(
    output_path=str(local_vcf_path),
    region=region,
    sample_id=sample_id,
    overwrite=True,
)

ag3.snp_calls_to_vcf(
    output_path=str(local_vcf_path_site_mask),
    region=region,
    site_mask=site_mask,
    sample_id=sample_id,
    overwrite=True,
)


def vcf_positions(path):
    with gzip.open(path, "rt") as f:
        return {int(line.split("\t")[1]) for line in f if not line.startswith("#")}

unmasked = vcf_positions(local_vcf_path)
masked = vcf_positions(local_vcf_path_site_mask)
removed = sorted(unmasked - masked)

pos = ag3.snp_sites(region="2RL:2,422,600-2,472,700", field="POS").compute()
fp = ag3.site_filters(region="2RL:2,422,600-2,472,700", mask="gamb_colu_arab").compute()
fp[pos == 2_412_345] 

# 1. Does the mask remove any sites in this region at all?
pos = ag3.snp_sites(region=region, field="POS").compute()
fp = ag3.site_filters(region=region, mask=site_mask).compute()
print(f"{(~fp).sum()} of {len(fp)} sites in the region fail the mask ({(~fp).mean():.1%})")

# 2. How many of the sample's variant sites did the mask remove?
print(f"VCF sites: {len(unmasked)} unmasked, {len(masked)} masked, {len(removed)} removed")

# 3. Check them against the filter itself.
pass_at = dict(zip(pos.tolist(), fp.tolist()))
print("removed sites that pass the mask (should be none):", [p for p in removed if pass_at[p]])
print("kept sites that fail the mask (should be none):", [p for p in masked if not pass_at[p]])
print("example removed positions:", removed[:5])

#######################

# VCF filename
# https://1240-vo-mz-koekemoer-vmf00101.cog.sanger.ac.uk/VBS24488.vcf.gz
af1 = malariagen_data.Af1(
    "simplecache::gs://vo_afun_release_master_us_central1",
    simplecache=dict(cache_storage="~/malariagen-data-python/gcs_cache"),
    results_cache="~/malariagen-data-python/results_cache",
)

sample_set = "1240-VO-MZ-KOEKEMOER-VMF00101"
sample_id = str(
    af1.sample_metadata(sample_sets=sample_set).iloc[0]["sample_id"]
)
region = "2RL:2,440,000-2,445,000"
site_mask = "funestus"

local_vcf_path = Path(f"{sample_id}_from_to_vcf.vcf.gz")
local_vcf_path_site_mask = Path(f"{sample_id}_{site_mask}.vcf.gz")
local_vcf_path.parent.mkdir(parents=True, exist_ok=True)

af1.snp_calls_to_vcf(
    output_path=str(local_vcf_path),
    region=region,
    sample_id = sample_id,
    overwrite=True,
)

af1.snp_calls_to_vcf(
    output_path=str(local_vcf_path_site_mask),
    region=region,
    site_mask = site_mask,
    sample_id = sample_id,
    overwrite=True,
)


unmasked = vcf_positions(local_vcf_path)
masked = vcf_positions(local_vcf_path_site_mask)
removed = sorted(unmasked - masked)

pos = af1.snp_sites(region="2RL:2,440,000-2,445,000", field="POS").compute()
fp = af1.site_filters(region="2RL:2,440,000-2,445,000", mask="funestus").compute()
fp[pos == 2_412_345] 

# 1. Does the mask remove any sites in this region at all?
pos = af1.snp_sites(region=region, field="POS").compute()
fp = af1.site_filters(region=region, mask=site_mask).compute()
print(f"{(~fp).sum()} of {len(fp)} sites in the region fail the mask ({(~fp).mean():.1%})")

# 2. How many of the sample's variant sites did the mask remove?
print(f"VCF sites: {len(unmasked)} unmasked, {len(masked)} masked, {len(removed)} removed")

# 3. Check them against the filter itself.
pass_at = dict(zip(pos.tolist(), fp.tolist()))
print("removed sites that pass the mask (should be none):", [p for p in removed if pass_at[p]])
print("kept sites that fail the mask (should be none):", [p for p in masked if not pass_at[p]])
print("example removed positions:", removed[:5])


# 1382 of 5001 sites in the region fail the mask (27.6%)
# VCF sites: 115 unmasked, 55 masked, 60 removed
# removed sites that pass the mask (should be none): []
# kept sites that fail the mask (should be none): []
# example removed positions: [2440062, 2440072, 2440133, 2440223, 2440224]