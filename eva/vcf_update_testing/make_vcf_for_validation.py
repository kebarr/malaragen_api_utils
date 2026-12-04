"""
Write a single-sample VCF for viewing in IGV, using snp_calls_to_vcf().

Usage:
    python make_vcf_for_validation.py OUTPUT_PATH [--dataset DATASET] [--sample-id SAMPLE_ID]
                           [--region REGION] [--fields FIELD [FIELD ...]] [--dont-include-missing]
                           [--repo-path PATH] [--simplecache-path PATH]
                           [--results-cache-path PATH]

Arguments:
    OUTPUT_PATH            Path for the output VCF; must end in .vcf.gz.

Options:
    --dataset              One of: Ag3, Af1, As1, Amin1, Adir1. Default: Ag3.
    --sample-id            Sample to export. Default (Ag3 only): VBS00256-4651STDY7017184.
    --region               Region to export, e.g. "2R:2,400,000-2,500,000".
                           Default (Ag3 only): 2R:2,400,000-2,500,000.
    --fields               FORMAT fields to include, any of: GT GQ AD MQ. Default: all four.
    --dont-include-missing Pass include_missing=None, so missing calls are not written
                           unless the site also has a non-ref allele. Default: include them.
    --repo-path            Parent directory the default cache paths, Default: $MALARIAGEN_REPO_PATH
                           if set, otherwise the current directory. To set it for every
                           session, add `export MALARIAGEN_REPO_PATH=/path/to/repo` to ~/.zshrc.
    --simplecache-path     Local cache for GCS data. Default: <repo-path>/gcs_cache_<dataset>.
    --results-cache-path   Results cache directory. Default: <repo-path>/results_cache.

    For datasets other than Ag3, --sample-id and --region must be given, as the
    defaults are Ag3 specific.

Examples:
    python make_vcf_for_validation.py out.vcf.gz
    python make_vcf_for_validation.py out.vcf.gz --region "3R:28,000,000-28,100,000" --fields GT GQ
    python make_vcf_for_validation.py out.vcf.gz --dataset Af1 --sample-id <SAMPLE_ID> --region "2RL:1-100,000"
    python make_vcf_for_validation.py out.vcf.gz --repo-path ~/malariagen-data-python
    MALARIAGEN_REPO_PATH=~/malariagen-data-python python make_vcf_for_validation.py out.vcf.gz
"""

import argparse
import os
from pathlib import Path
import requests

import malariagen_data
import pandas as pd

DATASET_CLASSES = {
    "Ag3": malariagen_data.Ag3,
    "Af1": malariagen_data.Af1,
    "As1": malariagen_data.As1,
    "Amin1": malariagen_data.Amin1,
    "Adir1": malariagen_data.Adir1,
}
VCF_FIELDS = ("GT", "GQ", "AD", "MQ")
AG3_DEFAULT_SAMPLE_ID = "VBS00256-4651STDY7017184"
AG3_DEFAULT_REGION = "2R:2,400,000-2,500,000"


def get_sample_set_from_sample_id(dataset, sample_id):
    sample_rec = dataset.sample_metadata().set_index("sample_id").loc[sample_id]
    return sample_rec.sample_set

def load_dataset(dataset_type:str = "Ag3", simplecache_path:str = "../gcs_cache_ag3", 
                 results_cache_path:str = "../results_cache")-> malariagen_data.AnophelesDataResource:
    dataset = DATASET_CLASSES[dataset_type](
        simplecache=dict(cache_storage=simplecache_path),
        results_cache=results_cache_path,
    )
    return dataset

def get_data_for_igv(dataset, sample_id)-> pd.DataFrame:
    sample_set = get_sample_set_from_sample_id(dataset, sample_id)
    try:
        result = dataset.wgs_data_catalog(sample_set)
    except ValueError:
        print(f"No data found for sample set {sample_set}.")
        return None
    return result


def load_data_write_vcf(output_path:str, 
                        dataset:malariagen_data.AnophelesDataResource , 
                        sample_id:str = AG3_DEFAULT_SAMPLE_ID,
                        region:str = AG3_DEFAULT_REGION,
                        fields:tuple = VCF_FIELDS,
                        include_missing:bool = True)-> str:
    sample_data_catalogue = get_data_for_igv(dataset, sample_id)
    if sample_data_catalogue is None:
        return None
    vcf_fileneme = sample_data_catalogue["snp_genotypes_vcf"].iloc[0]
    print(f"Writing VCF to {output_path} for sample {sample_id} in region {region}")
    dataset.snp_calls_to_vcf(output_path=output_path,
                            sample_id = sample_id,
                            region=region,
                            fields = fields,
                            include_missing = include_missing,
                            overwrite = True)
    return vcf_fileneme

# stolen from 2013: 
# https://stackoverflow.com/questions/16694907/download-a-large-file-in-python-with-requests/16696317#16696317
# avoids non-builtin wget module and subprocess calls
def download_file(url, parent:Path = Path(".")) -> str:
    local_filename = url.split('/')[-1]
    # NOTE the stream=True parameter below
    with requests.get(url, stream=True) as r:
        r.raise_for_status()
        with open(Path(parent, local_filename), 'wb') as f:
            for chunk in r.iter_content(chunk_size=8192): 
                f.write(chunk)
    return local_filename

def check_vcf_exists_download_if_not(vcf_url:str, local_path:Path)-> str:
    if not os.path.exists(local_path):
        print(f"Downloading {vcf_url} to {local_path}...")
        download_file(vcf_url, parent=Path(local_path).parent)
    else:
        print(f"File {local_path.stem} already exists, skipping download.")
    return local_path

def parse_args():
    parser = argparse.ArgumentParser(
        description="Write a single-sample VCF for IGV using snp_calls_to_vcf()."
    )
    parser.add_argument("output_path", help="Output VCF path; must end in .vcf.gz.")
    parser.add_argument("--dataset", choices=list(DATASET_CLASSES), default="Ag3")
    parser.add_argument("--sample-id", help=f"Default (Ag3 only): {AG3_DEFAULT_SAMPLE_ID}")
    parser.add_argument("--region", help=f"Default (Ag3 only): {AG3_DEFAULT_REGION}")
    parser.add_argument("--fields", nargs="+", choices=VCF_FIELDS, default=list(VCF_FIELDS),
                        help="FORMAT fields to include. Default: all.")
    parser.add_argument("--include-missing", action="store_true",
                        help="Call snp_calls_to_vcf with include_missing=None, dropping "
                             "sites whose only non-ref evidence is a missing call.")
    parser.add_argument("--repo-path", default=os.environ.get("MALARIAGEN_REPO_PATH", "."),
                        help="Directory the default cache paths are relative to. "
                             "Default: $MALARIAGEN_REPO_PATH if set, otherwise the current directory.")
    parser.add_argument("--simplecache-path", help="Default: <repo-path>/gcs_cache_<dataset>.")
    parser.add_argument("--results-cache-path", help="Default: <repo-path>/results_cache.")
    args = parser.parse_args()

    # The default sample and region only exist in Ag3.
    if args.dataset == "Ag3":
        args.sample_id = args.sample_id or AG3_DEFAULT_SAMPLE_ID
        args.region = args.region or AG3_DEFAULT_REGION
    elif args.sample_id is None or args.region is None:
        parser.error(f"--sample-id and --region are required for --dataset {args.dataset}")

    # Cache paths default to locations inside the repo path.
    repo_path = os.path.abspath(os.path.expanduser(args.repo_path))
    if not os.path.isdir(repo_path):
        parser.error(f"--repo-path {args.repo_path!r} is not a directory")
    if args.simplecache_path is None:
        args.simplecache_path = os.path.join(repo_path, f"gcs_cache_{args.dataset.lower()}")
    if args.results_cache_path is None:
        args.results_cache_path = os.path.join(repo_path, "results_cache")
    return args


if __name__ == "__main__":
    args = parse_args()
    print(f"Writing VCF to {args.output_path} for sample {args.sample_id} in region {args.region} "
          f"from dataset {args.dataset} with fields {args.fields}.")
    dataset = load_dataset(dataset_type=args.dataset, simplecache_path=args.simplecache_path,
                           results_cache_path=args.results_cache_path)
    print("Loaded dataset.")
    vcf_filename = load_data_write_vcf(output_path=args.output_path, dataset=dataset,
                                       sample_id=args.sample_id, region=args.region,
                                       fields=tuple(args.fields),
                                       include_missing=True if args.include_missing else False)
    if vcf_filename is None:
        raise SystemExit(f"No reference VCF found for sample {args.sample_id}.")
    print(f"{vcf_filename}")
    # Reference VCF is saved next to the output VCF, under its name from the catalogue URL
    reference_dir = Path(args.output_path).resolve().parent
    reference_path = reference_dir / vcf_filename.split("/")[-1]
    check_vcf_exists_download_if_not(vcf_url=vcf_filename, local_path=reference_path)
    # Last line of stdout; validate_vcf.sh parses it for REFERENCE_VCF
    print(f"Reference VCF: {reference_path}")


