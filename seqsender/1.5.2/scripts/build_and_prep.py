#!/usr/bin/env python3

import argparse
import logging
import shutil
from pathlib import Path

import pandas as pd

from seqsender_ops.cli import (
    seqsender_prep,
)
from seqsender_ops.files import (
    combine_passed_samples,
    stage_samples,
    upload_reads,
    write_tarball,
)
from seqsender_ops.logging_config import (
    setup_logging,
)
from seqsender_ops.metadata import (
    build_sample_metadata,
    write_metadata_template,
    write_sample_metadata,
)
from seqsender_ops.models import (
    DATABASES,
    BuildOptions,
    SampleError,
)
from seqsender_ops.validation import (
    validate_sample,
    write_validation_summary,
)

logger = logging.getLogger("build_and_prep")


def parse_args():
    parser = argparse.ArgumentParser(description="Builds, prepares, and validates submission files for seqsender")
    parser.add_argument("--metadata_file", type=Path, required=True, help="Terra table TSV; its first column, 'entity:<table_name>_id', holds the sample IDs")
    parser.add_argument("--config_file", type=Path, required=True, help="Path to the seqsender configuration file")
    parser.add_argument("--sample_ids", nargs="+", required=True, help="Sample IDs to be submitted")
    parser.add_argument("--bioproject", type=str, required=True, help="NCBI BioProject ID to submit to")

    # Terra lists these in the same order as the sample IDs
    parser.add_argument("--assembly_fastas", nargs="*", type=Path, default=[], help="Required for GenBank; one assembly FASTA per sample")
    parser.add_argument("--read1_fastqs", nargs="*", type=Path, default=[], help="Required for SRA; one 'read1' FASTQ per sample")
    parser.add_argument("--read2_fastqs", nargs="*", type=Path, default=[], help="Optional for SRA; leave out for single-end reads; one 'read2' FASTQ per sample")

    # with a transfer bucket, NCBI fetches the reads from the bucket ('cloud'); without one, seqsender uploads them over FTP ('local')
    parser.add_argument("--sra_transfer_bucket", type=str, help="Optional; NCBI-readable bucket the passing samples' reads are copied to")

    parser.add_argument("--seqsender_organism_tag", type=str, required=True, choices=["FLU", "COV", "OTHER"], help="seqsender organism passed to `seqsender prep --organism`; options include 'FLU', 'COV', or 'OTHER'")
    parser.add_argument("--biosample", action="store_true")
    parser.add_argument("--sra", action="store_true")
    parser.add_argument("--genbank", action="store_true")
    parser.add_argument("--validation_only", action="store_true", help="Validate only; don't copy the reads to --sra_transfer_bucket")
    parser.add_argument("--output_dir", type=Path, default=Path.cwd(), help="Directory to write the submission files to; populates 'builds' and 'submit' directories")
    return parser.parse_args()


def check_args(args) -> None:
    """Exits on problems with the inputs as a whole; problems with a single sample only fail that sample"""
    if not any(getattr(args, db.name) for db in DATABASES):
        raise SystemExit("ERROR: choose at least one of --biosample, --sra or --genbank")
    if args.sra and not args.read1_fastqs:
        raise SystemExit("ERROR: --read1_fastqs is required for SRA submission")
    if args.genbank and not args.assembly_fastas:
        raise SystemExit("ERROR: --assembly_fastas is required for GenBank submission")
    if args.genbank and args.seqsender_organism_tag not in ("FLU", "COV"):
        raise SystemExit(f"ERROR: GenBank submission is only supported for --seqsender_organism_tag FLU and COV, not {args.seqsender_organism_tag}")
    if args.sra_transfer_bucket and not args.sra_transfer_bucket.startswith("gs://"):
        raise SystemExit(f"ERROR: --sra_transfer_bucket must be a gs:// bucket, not {args.sra_transfer_bucket}")

    # Terra won't allow duplicate samples to exist in the same table; just adding as a precaution
    duplicate_ids = sorted({sample_id for sample_id in args.sample_ids if args.sample_ids.count(sample_id) > 1})
    if duplicate_ids:
        raise SystemExit(f"ERROR: --sample_ids must be unique; repeated: {', '.join(duplicate_ids)}")

    for name in ("assembly_fastas", "read1_fastqs", "read2_fastqs"):
        files = getattr(args, name)
        if files and len(files) != len(args.sample_ids):
            raise SystemExit(f"ERROR: {len(files)} {name} given for {len(args.sample_ids)} sample_ids; they must be the same length and order")

    # read1/2 FASTQ files must be unique so they don't get overwritten in 'builds/raw_reads'
    if args.sra:
        names = [read.name for read in args.read1_fastqs + args.read2_fastqs]
        duplicates = sorted({name for name in names if names.count(name) > 1})
        if duplicates:
            raise SystemExit(f"ERROR: read files must have unique names; repeated: {', '.join(duplicates)}")

    # check that each sample has its own assembly FASTA
    if args.genbank:
        fastas = [str(fasta) for fasta in args.assembly_fastas]
        shared = [sample_id for sample_id, fasta in zip(args.sample_ids, fastas) if fastas.count(fasta) > 1]
        if shared:
            raise SystemExit(f"ERROR: each sample needs its own assembly FASTA; these sample_ids share one: {', '.join(shared)}")


def check_metadata_table(
    metadata_df: pd.DataFrame,
    sample_column: str,
    sample_ids: list[str],
) -> None:
    """
    Exits unless `sample_column` is an 'entity:<table_name>_id' column with exactly one row for each sample ID.
    A Terra table always has this column first and can't have a row without a sample ID, so these checks are only a precaution.
    """
    if not sample_column.startswith("entity:"):
        raise SystemExit(f"ERROR: the metadata table's first column must be 'entity:<table_name>_id', not '{sample_column}'")

    table_ids = metadata_df[sample_column].tolist()
    missing = [sample_id for sample_id in sample_ids if sample_id not in table_ids]
    if missing:
        raise SystemExit(f"ERROR: sample_ids not in the metadata table: {', '.join(missing)}")

    repeated = [sample_id for sample_id in sample_ids if table_ids.count(sample_id) > 1]
    if repeated:
        raise SystemExit(f"ERROR: sample_ids with more than one row in the metadata table: {', '.join(repeated)}")


def main():
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    setup_logging(args.output_dir / "seqsender_build_and_prep.log")

    # checks input args are valid; exit early if not
    check_args(args)
    options = BuildOptions.from_args(args)

    # the Terra table is the base of each sample's metadata.csv; first column should be 'entity:<table_name>_id' and hold all sample IDs
    metadata_df = pd.read_csv(args.metadata_file, sep="\t", dtype=str, keep_default_na=False)
    sample_column = metadata_df.columns[0]  # e.g. 'entity:<table_name>_id'

    # checks metadata table is valid; exit early if not
    check_metadata_table(
        metadata_df=metadata_df,
        sample_column=sample_column,
        sample_ids=args.sample_ids,
    )

    logger.info(f"Preparing {len(args.sample_ids)} samples for {', '.join(db.name for db in options.target_dbs)}")

    builds_dir = args.output_dir / "builds"
    submit_dir = args.output_dir / "submit"

    # 1. stage only the files the selected databases use
    samples = stage_samples(
        builds_dir=builds_dir,
        sample_ids=args.sample_ids,
        assembly_fastas=args.assembly_fastas if options.genbank else [],
        read1_fastqs=args.read1_fastqs if options.sra else [],
        read2_fastqs=args.read2_fastqs if options.sra else [],
    )

    # 2. fill in the columns build_and_prep sets itself; the samples are checked in step 4
    for sample in samples:
        sample.metadata = build_sample_metadata(
            sample=sample,
            metadata_df=metadata_df,
            sample_column=sample_column,
            options=options,
        )

    # 3. the template of required columns is written even if every sample fails validation below
    table_name = sample_column.removeprefix("entity:").removesuffix("_id")
    write_metadata_template(
        built_metadata_df=pd.concat([sample.metadata for sample in samples]),
        sample_column=sample_column,
        options=options,
        template_file=args.output_dir / f"{table_name}_template.tsv",
    )

    # 4. validate each sample on its own; a sample that fails is left out of the submission
    for sample in samples:
        try:
            # build_and_prep's own checks, then seqsender's
            validate_sample(
                sample=sample,
                options=options,
            )
            write_sample_metadata(
                sample=sample,
                options=options,
            )
            seqsender_prep(
                submission_dir=builds_dir,
                submission_name=sample.sample_id,
                metadata_file=sample.metadata_csv,
                fasta_file=sample.fasta,
                prep_log=sample.prep_log,
                options=options,
            )
        except SampleError as error:
            sample.error = str(error)

        if sample.passed:
            logger.info(f"{sample.sample_id}: PASS")
        else:
            logger.warning(f"{sample.sample_id}: FAIL: {sample.error}")

    # 5. combine the passing samples into submit/ and prep them together, the way `seqsender submit` will;
    # catches conflicts between samples (e.g. duplicate entries) before any reads are uploaded or the tarball is written
    passed_samples = [sample for sample in samples if sample.passed]
    if passed_samples:
        combine_passed_samples(
            passed_samples=passed_samples,
            submit_dir=submit_dir,
            config_file=options.config_file,
            include_reads=not options.sra_transfer_bucket,
        )
        try:
            seqsender_prep(
                submission_dir=submit_dir,
                submission_name="combined_prep",
                metadata_file=submit_dir / "metadata.csv",
                fasta_file=submit_dir / "sequence.fasta" if options.genbank else None,
                prep_log=builds_dir / "combined.seqsender_prep.log",
                options=options,
            )
            logger.info("The collection of passing samples also pass 'seqsender prep' validation together as one unit")
        except SampleError as error:
            logger.warning(f"The passing samples fail seqsender prep together: {error}")
            for sample in passed_samples:
                sample.error = f"passed on its own, but the passing samples fail seqsender prep together: {error}"

        # prep writes to 'submit/combined_prep/'; removed so it isn't in the tarball
        shutil.rmtree(submit_dir / "combined_prep", ignore_errors=True)

    write_validation_summary(samples, args.output_dir)

    # 6. exit if no samples passed, on their own or together
    if not any(sample.passed for sample in samples):
        logger.warning("No samples passed seqsender prep; no submission tarball written")
        return

    # --validation_only stops here: the reads aren't copied to the bucket and no submission tarball is written
    if options.validation_only:
        logger.info("--validation_only: skipping read upload to google bucket; skipping creation of submission tarball")
        return

    # 7. copy the passing samples' reads to the `--sra_transfer_bucket` if appropriate
    if options.sra and options.sra_transfer_bucket:
        upload_reads(
            passed_samples=passed_samples,
            read_bucket=options.sra_transfer_bucket,
        )

    # 8. tar submit/ for the submit task
    write_tarball(
        submit_dir=submit_dir,
        tarball=args.output_dir / "seqsender_post_validation_checkpoint.tar.gz",
    )


if __name__ == "__main__":
    main()
