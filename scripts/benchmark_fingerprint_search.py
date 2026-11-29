"""Compare exact 2048-bit search plans on one table of precomputed fingerprints.

Input is Parquet (id BIGINT, fp BLOB, n INTEGER, p USMALLINT[8]).
Use fingerprints generated with the same duckSMILES build for all rows.
Run from a checkout with the two historical commits in its Git history.
"""
import argparse
import csv
import importlib.util
import random
import subprocess
import sys
import tempfile
from pathlib import Path
from time import perf_counter_ns

import duckdb

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
import ducksmiles_embedded as current

REVISIONS = {
    "original": "b0c03d368d0629793b474172732d3b7d785f3791",
    "first_segments": "40b6723b2bb9c72f761da7b3b471e0fb554f6698",
}


def read_version(name, directory):
    path = directory / (name + ".py")
    path.write_bytes(subprocess.check_output(
        ["git", "show", REVISIONS[name] + ":python/ducksmiles_embedded.py"], cwd=ROOT))
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def run(args, directory):
    rng = random.Random(args.seed)
    db = duckdb.connect(str(directory / "benchmark.db"), config={"threads": args.threads})
    db.load_extension(args.extension)
    db.execute("CREATE TEMP TABLE pool AS SELECT id,fp,n,p FROM read_parquet(?) ORDER BY id LIMIT ?",
               [args.input, args.size])
    invalid = db.execute("""
        SELECT count(*) FROM pool
        WHERE id IS NULL OR fp IS NULL OR octet_length(fp) != 256
           OR n IS DISTINCT FROM bit_count(fp::BIT) OR n IS DISTINCT FROM list_sum(p)
    """).fetchone()[0]
    if invalid:
        raise ValueError(f"{invalid} input rows have missing IDs or inconsistent fingerprint metadata")
    modules = {name: read_version(name, directory) for name in REVISIONS}
    indices = {name: (m.FingerprintIndex(db), m.MorganFingerprint()) for name, m in modules.items()}
    for use_segments, label in [(False, "improved"), (True, "improved_segments")]:
        indices[label] = (current.FingerprintIndex(db, use_segments=use_segments),
                          current.MorganFingerprint())
    ids = [r[0] for r in db.execute("SELECT id FROM pool ORDER BY id").fetchall()]
    if len(ids) < args.queries or len(set(ids)) != len(ids):
        raise ValueError("The corpus needs enough rows with unique integer IDs")
    query_ids = rng.sample(ids, args.queries)
    heldout = query_ids[::2]
    db.execute("""
        INSERT INTO ducksmiles_fingerprints.entries
            (generation,radius,width,id,bits,popcount,segment_counts)
        SELECT 'bench',2,2048,id,fp,n,p FROM pool
        WHERE NOT list_contains(?::BIGINT[],id) ORDER BY id
    """, [heldout])
    queries = db.execute("SELECT id,fp FROM pool WHERE list_contains(?::BIGINT[],id) ORDER BY id",
                         [query_ids]).fetchall()
    db.execute("DROP TABLE pool")
    db.execute("CHECKPOINT")
    population = len(ids) - len(heldout)
    version = db.execute("SELECT extension_version FROM duckdb_extensions() WHERE extension_name='ducksmiles'").fetchone()[0]
    print(f"DuckDB {duckdb.__version__}, duckSMILES {version}, {population} indexed", flush=True)

    def search(method, fp, threshold):
        if method == "direct_sql":
            hits = db.execute("""
                SELECT id, tanimoto_bit(bits, ?::BLOB) score
                FROM ducksmiles_fingerprints.entries
                WHERE generation=? AND radius=? AND width=? AND score>=?
                ORDER BY score DESC,id LIMIT ?
            """, [fp, "bench", 2, 2048, threshold, args.limit]).fetchall()
            return hits, population
        if method in indices:
            idx, definition = indices[method]
            result = idx.search_bits("bench", definition, fp, threshold=threshold, limit=args.limit)
            return [(h.molecule_id, h.score) for h in result.hits], result.candidates_scored
        # Full scan with the same generation selection, candidate count and top-k contract.
        hits, count = db.execute("""
            WITH cohort AS MATERIALIZED (
                SELECT id,bits FROM ducksmiles_fingerprints.entries
                WHERE generation=? AND radius=? AND width=?
            ), ranked AS (
                SELECT id,tanimoto_bit(bits,?::BLOB) score FROM cohort
                WHERE score>=? ORDER BY score DESC,id LIMIT ?
            )
            SELECT list(struct_pack(id:=id,score:=score) ORDER BY score DESC,id),
                   (SELECT count(*) FROM cohort) FROM ranked
        """, ["bench", 2, 2048, fp, threshold, args.limit]).fetchone()
        return [(h["id"], h["score"]) for h in hits or ()], count

    methods = ["full", "direct_sql", *indices]
    jobs = [(i, fp, t) for i, fp in queries for t in args.thresholds]
    for method in methods:
        search(method, queries[0][1], args.thresholds[0])
    with open(args.output, "x", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["rows", "threads", "query", "held_out", "threshold", "trial",
                         "method", "candidates", "hits", "ms"])
        for trial in range(args.repeats):
            rng.shuffle(jobs)
            for i, fp, t in jobs:
                rng.shuffle(methods)
                outputs = {}
                for method in methods:
                    start = perf_counter_ns()
                    hits, count = search(method, fp, t)
                    elapsed = (perf_counter_ns() - start) / 1e6
                    outputs[method] = hits
                    writer.writerow([population, args.threads, i, int(i in heldout), t, trial,
                                     method, count, len(hits), round(elapsed, 6)])
                if any(rows != outputs["full"] for rows in outputs.values()):
                    raise AssertionError(f"Ranked results differ for query {i}, threshold {t}")
            out.flush()
            print(f"verified pass {trial + 1}/{args.repeats}", flush=True)
    db.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input")
    parser.add_argument("output")
    parser.add_argument("--extension", default="ducksmiles")
    parser.add_argument("--size", type=int, default=250000)
    parser.add_argument("--queries", type=int, default=24)
    parser.add_argument("--thresholds", type=float, nargs="+", default=[0.5, 0.7, 0.9])
    parser.add_argument("--limit", type=int, default=10)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--seed", type=int, default=9821)
    args = parser.parse_args()
    if min(args.queries, args.repeats, args.size, args.threads, args.limit) < 1:
        parser.error("query count, repeats, input size, threads and limit must all be positive")
    if args.limit > 1_000_000 or not all(0 <= t <= 1 for t in args.thresholds):
        parser.error("limit must be at most 1000000 and thresholds must be in [0, 1]")
    with tempfile.TemporaryDirectory(prefix="ducksmiles-search-") as tmp:
        run(args, Path(tmp))
