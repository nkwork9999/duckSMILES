# Exact fingerprint search on DuckDB

This experiment evaluates whether a tighter Tanimoto bound saves time when a single Python caller searches an on-disk DuckDB index. The adoption criterion is lower query latency with identical IDs, scores and ordering, including ties at the threshold. The default API also returns the number of candidates admitted to scoring.

## Adoption decision

Use the improved total-popcount range as the default Python index path. In all six combinations of threshold and thread count on the 249,443-row index, it reduced both median and p95 search latency relative to the original API. At threshold 0.9 on one thread, median time fell from 128.03 to 79.47 ms and p95 fell from 162.99 to 95.72 ms. Candidate counts were identical for those two methods. Both perform the same logical filter. The change computes its endpoints once and reduces the work DuckDB does per row.

Keep the eight-segment mode experimental. At threshold 0.9 it admitted 84.5 candidates per query on average, compared with 93,181 for the improved default, yet took 124.59 ms on one thread and 73.16 ms on four. The improved default took 79.47 and 48.66 ms, respectively. For a consumer that only needs ranked hits, direct SQL had the lowest median times on the 249,443-row table at 0.5 and 0.7. At 0.9 its median was close to the improved default. These conclusions apply to warm top-ten searches with this build and hardware. Larger libraries, concurrent callers and cold storage can change the results.

## Search methods

| CSV method | Work performed |
|---|---|
| `direct_sql` | Score every selected row with `tanimoto_bit` and return the top hits. The harness supplies the known table size for the diagnostic candidate count. |
| `full` | Score the cohort and also obtain its size inside the timed query. |
| `original` | Run the Python API at `b0c03d3`. Evaluate the ratio of smaller to larger bit counts for each row. |
| `first_segments` | Run the Python API at `40b6723`. Also check the maximum possible overlap in each of eight segments. |
| `improved` | Compute the inclusive integer range of eligible total bit counts once per query. DuckDB filters a numeric column, scores the surviving rows and materializes the IDs and scores used by the result and count. |
| `improved_segments` | Apply the same range, then the bound on overlap across eight 32-byte segments. Bind the query counts as eight scalar parameters. Registration computes the counts directly from BLOB slices. |

For a query with `q > 0` set bits, a candidate with `n` set bits can only reach a positive threshold `t` if `min(n,q)/max(n,q) >= t`. The accepted integers form one interval. Its two endpoints use binary search and the same rounded division as scoring. This preserves equality even at floating-point boundaries where multiplying by the threshold and rounding to an integer could discard a hit. A zero query has score zero against every row in duckSMILES. At threshold zero all rows qualify for exact scoring.

## Method

- The search harness runs against one shared, physical table, with identical row order, fingerprints, generation, radius, width and limit for every implementation. The query fingerprint is already available in memory, as it would be when calling `search_bits`.
- The benchmark warms each method once, then shuffles queries, thresholds and method order with a fixed seed. It checks the complete ordered top ten against exhaustive SQL on every trial. Half of the query IDs are removed from the index. Other records can legitimately have the same fingerprint as a held-out record.
- Wall-clock times include the Python method call, SQL binding, execution and result decoding. Registration, connection setup and computation of the query molecule's fingerprint are outside search timings. The direct SQL control exposes the cost of returning just the ranked hits.
- The full ZINC Parquet contains 249,455 IDs and 247,756 distinct 256-byte fingerprints. The fifth, fiftieth and ninety-fifth percentiles of the total popcount are 31, 45 and 58. Every stored segment-count sum matched the total. The file SHA-256 is `43b8ff8bc0c4110492569a256096d3dc8f9dcf185b2bef2dd7ddec72705b1b70`.
- Runs use an Apple M1 with 16 GiB of memory, DuckDB 1.5.6 and the signed community duckSMILES build `ff7c681`. Reported times describe warm searches on a shared workstation. Query identifiers in the measurements refer to source records.
- The ZINC input contains 249,455 unique trimmed SMILES strings. Its SHA-256 is `35e3f1a52b1badc0697e373d73a18ad773f415936ff992f4c6baa2e067b3e6ae`. The smaller NCI input contains 4,999 records with SHA-256 `91e71c015f14939837f2943dcc904f7c87e5a3a0124d82b05c28ad2f23004def`. All fingerprints were computed by duckSMILES. [ZINC input](https://github.com/the-matter-lab/chemical_vae/blob/a509dc613c4c9be54d448a34829bab25bcf09a79/models/zinc/250k_rndm_zinc_drugs_clean_3.csv) · [NCI input](https://github.com/rdkit/rdkit/blob/master/Data/NCI/first_5K.smi)

## Measured search latency

Values are warm median milliseconds per query. The CSV files contain every call. The JSON summary also reports p95 latency, mean candidate counts, held-out hit rates and paired speedups. The intervals in the JSON resample query IDs (2,000 bootstrap draws of per-query median ratios) and describe this query sample.

| Table and threads | Threshold | Direct SQL | Full, with count | Original API | Improved default | First eight segments | Improved eight segments |
|---|---:|---:|---:|---:|---:|---:|---:|
| NCI 4,987 (1 thread) | 0.5 | 7.46 | 7.35 | 9.67 | 8.02 | 23.86 | 15.51 |
| NCI 4,987 (1 thread) | 0.7 | 6.64 | 7.65 | 9.26 | 7.59 | 20.19 | 14.77 |
| NCI 4,987 (1 thread) | 0.9 | 6.31 | 7.49 | 8.93 | 7.46 | 17.77 | 13.90 |
| ZINC 99,990 (1 thread) | 0.5 | 41.72 | 44.43 | 67.67 | 35.46 | 229.88 | 91.99 |
| ZINC 99,990 (1 thread) | 0.7 | 34.70 | 40.75 | 57.87 | 35.23 | 187.44 | 73.48 |
| ZINC 99,990 (1 thread) | 0.9 | 31.92 | 43.66 | 51.55 | 32.19 | 118.38 | 45.12 |
| ZINC 249,443 (1 thread) | 0.5 | 89.05 | 105.28 | 151.89 | 92.92 | 533.62 | 200.83 |
| ZINC 249,443 (1 thread) | 0.7 | 82.30 | 102.52 | 143.88 | 90.06 | 476.91 | 182.69 |
| ZINC 249,443 (1 thread) | 0.9 | 84.54 | 105.49 | 128.03 | 79.47 | 291.40 | 124.59 |
| ZINC 249,443 (4 threads) | 0.5 | 53.52 | 53.47 | 79.39 | 55.18 | 296.40 | 112.37 |
| ZINC 249,443 (4 threads) | 0.7 | 49.65 | 54.96 | 77.08 | 52.87 | 255.20 | 100.72 |
| ZINC 249,443 (4 threads) | 0.9 | 50.23 | 56.11 | 70.29 | 48.66 | 155.35 | 73.16 |

The two 249,443-row runs used the same 24 queries, 12 held-out query IDs, seed 9821, thresholds 0.5, 0.7 and 0.9, and three passes. Corpus preparation and registration were paused during those runs. The 99,990-row run used 20 queries, 10 held out, and overlapped data preparation. The NCI run used 24 queries, 12 held out, and overlapped data preparation. Compare methods within a run.

## Cost of eight segment counts

A separate diagnostic ran four projections on 100,000 ZINC rows with a precomputed query and the same total-count interval. At threshold 0.9, counting rows that passed the interval took 2.57 ms. Summing the native exact scores of those rows took 14.62 ms. Counting rows that passed both the interval and the eight-segment bound took 34.94 ms. Adding scoring to that last query took it to 37.35 ms. These are independent warm medians over 12 queries and three passes. They include SQL binding and ran during corpus preparation, so the differences are indicative rather than isolated operator timings. The eight-segment check alone cost more than exact scoring after the total-count filter.

A separate layout trial exposed the eight counts as individual numeric columns. On 99,988 rows at threshold 0.9 this reduced the median of that diagnostic from 27.64 ms for the array to 21.98 ms for physical columns. The total-count filter in the same diagnostic took 13.29 ms. We retained the optional array layout.

Adding eight unsigned 16-bit counts means 16 logical bytes per new 2048-bit fingerprint. At 100,000 rows a checkpointed production-schema file grew from 9,187,328 to 9,973,760 bytes (8.56%). This storage comparison used identical precomputed fingerprints, row order, IDs and generation keys. It excludes computation of the fingerprints. At 4,999 and 20,000 rows both files occupied the same number of database pages.

## Registration

Each run used a fresh on-disk index, one thread and one call to `replace` followed by `CHECKPOINT`. Timing excludes extension load and index construction. The three methods rotated order. Each accepted all input rows. The 4,999-row NCI medians for original, improved default and eight segments were 11.13, 9.90 and 9.73 seconds. NCI used the earlier hex-based segment construction. The 20,000-row ZINC medians using BLOB slices for new segment counts were 102.44, 116.27 and 112.06 seconds. The ZINC data span two dates and varying machine load: five records were recovered from the first session and four were completed in the second. The final consecutive original and improved default registrations took 110.424 and 110.457 seconds. These observations do not establish a registration speedup.

## Verification

All 4,968 timed calls across the four reported runs returned the same ranked hits as their paired exhaustive reference. Both new modes matched a separate Python oracle for the hit IDs, scores, order and exact candidate counts across 2,320 cases. The full Python suite passed 22 tests on DuckDB 1.5.6 and 2.0.0, including legacy files, mixed writers, zero queries, exact threshold boundaries and maximum result limits. On DuckDB 1.4.5 only the segment-construction SQL was checked. The Rust workspace suite passed 1,434 tests and ignored two.

## Reproduction

From a checkout containing both historical commits, install the DuckDB Python package and the matching duckSMILES extension. Prepare an input Parquet file with the query below. The relation `molecules` supplies unique integer `id` values and valid `smiles` strings. For the ZINC CSV use its one-based source row number as the ID and strip surrounding whitespace from the SMILES.

```sql
LOAD ducksmiles;
COPY (
    WITH parsed AS MATERIALIZED (
        SELECT id, morgan_fp_bits(smiles) AS fp FROM molecules
    )
    SELECT id, fp, bit_count(fp::BIT) AS n,
           list_transform(range(8), lambda i:
               bit_count(fp[32*i+1:32*i+32]::BIT))::USMALLINT[8] AS p
    FROM parsed WHERE fp IS NOT NULL
) TO 'fingerprints.parquet' (FORMAT parquet);
```

```sh
python scripts/benchmark_fingerprint_search.py fingerprints.parquet timings.csv
python tasks/evidence/partition-search/check_exactness.py
python -m unittest discover -s python -v
```

The benchmark accepts `--extension` for an installed extension path, `--size` for the maximum number of source rows and `--threads` for DuckDB parallelism. The correctness check and unit tests accept `DUCKSMILES_TEST_EXTENSION`. The independent oracle compares six widths against Python integer intersections and unions, including sparse and dense data, zero queries, mixed legacy rows, ties, and thresholds one floating-point step from an observed score.
