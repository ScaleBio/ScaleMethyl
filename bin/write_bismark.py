#!/usr/bin/env python
"""
Write Bismark coverage files, one file per passing cell
https://github.com/anders-biostat/MethSCAn/blob/master/docs/tutorial.md#what-you-will-need
"""
import duckdb
import argparse
import subprocess
import threading
import os
from pathlib import Path
from reporting.reporting import Utils


def wait_for_bgzip(gzip_process: subprocess.Popen, errors: list):
    """
    Wait for bgzip to finish. If the duckdb query fails before opening the named pipe, bgzip would
    block forever waiting for a writer, so briefly open (and close) the write end to give it EOF.
    """
    while True:
        try:
            gzip_process.wait(timeout=0.5)
            return
        except subprocess.TimeoutExpired:
            if errors:
                try:
                    os.close(os.open("./duckdb.pipe", os.O_WRONLY | os.O_NONBLOCK))
                except OSError:
                    pass  # no reader yet; try again


def write_to_pipe(met_calls: list[str], bc: str, errors: list):
    """
    Send duckdb query to named pipe
    """
    file_names = [file.name for file in met_calls]
    try:
        _query(file_names, bc)
    except Exception as e:
        # reported to the main thread, which unblocks bgzip and fails the task
        errors.append(e)


def _query(file_names: list[str], bc: str):
    duckdb.query(
        f"""
        COPY(
            SELECT
                chr,
                pos + 1 AS start,
                pos + 1 AS "end",
                ROUND(100.0 * methylated / (methylated + unmethylated), 2) as perc_methylated,
                methylated,
                unmethylated
            FROM read_parquet({file_names})
            WHERE barcode = '{bc}'
        ) TO './duckdb.pipe' (FORMAT CSV, HEADER false, DELIMITER '\t');
    """
    )


def write_bismark(met_calls: list, barcodes: list, context: str):
    """
    Writes Bismark coverage format files, one file per passing cell.

    Args:
        met_calls: Parquet file containing methylation calls.
        barcodes: Passing barcodes for this well coordinate.
        context: CG or CH
    """
    outdir = Path.cwd() / context
    outdir.mkdir(exist_ok=True)
    if not Path("duckdb.pipe").exists():
        os.mkfifo("duckdb.pipe")
    for bc in barcodes:
        # send query to thread which will write to named pipe (FIFO) that is input to bgzip
        errors = []
        query_thread = threading.Thread(target=write_to_pipe, args=(met_calls, bc, errors), daemon=True)
        query_thread.start()
        with open(outdir / f"{bc}.{context}.cov.gz", "wb") as f:
            gzip_process = subprocess.Popen(["bgzip", "-c", "./duckdb.pipe"], stdout=f)
            wait_for_bgzip(gzip_process, errors)
        query_thread.join()
        if errors:
            raise errors[0]
        if gzip_process.returncode != 0:
            raise RuntimeError(f"bgzip failed for {bc} with exit code {gzip_process.returncode}")
    os.unlink("duckdb.pipe")


def main():
    parser = argparse.ArgumentParser("Write per-cell Bismark coverage files")
    parser.add_argument("--met_calls", type=Path, nargs="+", help="Parquet file with met calls")
    parser.add_argument(
        "--all_cells",
        type=Path,
        nargs="+",
        help="File with all cell barcode information",
    )
    parser.add_argument("--sample", required=True, help="Sample name with well coordinate")
    parser.add_argument(
        "--context",
        type=str,
        choices=["CG", "CH"],
        help="Context of methylation calls",
    )
    args = parser.parse_args()
    write_bismark(
        met_calls=args.met_calls,
        barcodes=Utils.get_passing_cells(args.all_cells, args.sample),
        context=args.context,
    )


if __name__ == "__main__":
    main()
