import math
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import duckdb

from ducksmiles_embedded import FingerprintIndex, MorganFingerprint, ScaffoldSampler, SimilarityEdge, SimilarityHit


class FingerprintTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = str(Path(directory.name) / "molecules.duckdb")
        self.db = self.connect()
        self.addCleanup(self.db.close)
        self.index = FingerprintIndex(self.db)
        self.definition = MorganFingerprint(radius=2, bits=128)

    def connect(self):
        extension = os.getenv("DUCKSMILES_TEST_EXTENSION")
        db = duckdb.connect(self.path, config={"allow_unsigned_extensions": bool(extension)})
        db.load_extension(extension or "ducksmiles")
        return db

    def test_results_match_complete_sort_and_include_exact_threshold(self):
        molecules = [(4, "CCO"), (1, "CCO"), (3, "CCN"), (2, "O"), (5, None), (6, "invalid")]
        self.assertEqual(self.index.replace("batch-1", self.definition, molecules), 4)
        for other in (MorganFingerprint(3, 128), MorganFingerprint(2, 256)):
            self.index.replace("batch-1", other, [(99, "CCO")])
        self.index.replace("batch-2", self.definition, [(98, "CCO")])
        expected = self.db.execute("""
            SELECT id, tanimoto_bit(morgan_fp_bits(smiles, 2, 128),
                                   morgan_fp_bits('CCO', 2, 128)) score
            FROM unnest(?::STRUCT(id BIGINT, smiles VARCHAR)[]) AS t(m)
            CROSS JOIN LATERAL (SELECT m.id, m.smiles)
            WHERE score IS NOT NULL ORDER BY score DESC, id
        """, [[{"id": i, "smiles": s} for i, s in molecules]]).fetchall()
        for threshold in (0.0, expected[-2][1], 0.5, 0.8, 0.95, 1.0):
            for limit in (1, 20):
                result = self.index.search("batch-1", self.definition, "CCO", threshold=threshold, limit=limit)
                self.assertEqual(result.hits, tuple(SimilarityHit(i, score)
                    for i, score in expected if score >= threshold)[:limit])
                self.assertLessEqual(result.candidates_scored, len(expected))
        self.assertEqual(self.index.search("batch-1", self.definition, "invalid").hits, ())

    def test_default_index_uses_only_total_counts(self):
        definition = MorganFingerprint()
        self.index.replace("small", definition, [(1, "C"), (2, "O")])
        result = self.index.search("small", definition, "C", threshold=1.0)
        self.assertEqual(result.hits, (SimilarityHit(1, 1.0),))
        self.assertEqual(result.candidates_scored, 2)

    def test_search_by_id_uses_stored_fingerprint_and_excludes_only_that_id(self):
        definition = MorganFingerprint()
        for segmented in (False, True):
            with self.subTest(segmented=segmented):
                index = FingerprintIndex(self.db, use_segments=segmented)
                index.replace("batch", definition, [(1, "CCO"), (3, "OCC"), (5, "CCO"), (7, "CCN")])
                index.replace("other", definition, [(0, "CCO")])
                index.replace("batch", self.definition, [(0, "CCO")])
                expected = index.search("batch", definition, "CCO", limit=4)
                for molecule_id in (1, 3, 5):
                    result = index.search_by_id("batch", definition, molecule_id, limit=2)
                    self.assertEqual(result.hits, tuple(h for h in expected.hits if h.molecule_id != molecule_id)[:2])
                    self.assertEqual(result.candidates_scored, expected.candidates_scored - 1)
                self.assertEqual(index.search_by_id("batch", definition, 1, threshold=1, limit=1).hits,
                                 (SimilarityHit(3, 1.0),))
                self.assertEqual(index.search_by_id("other", definition, 0).hits, ())
                with self.assertRaises(KeyError):
                    index.search_by_id("batch", definition, 0)
                for invalid in (True, "1", 2**63):
                    with self.assertRaises(ValueError):
                        index.search_by_id("batch", definition, invalid)

    def test_search_by_id_keeps_one_snapshot_when_the_index_is_replaced(self):
        self.index.replace("batch", self.definition, [(1, "CCO"), (2, "OCC")])
        match_bits = self.index._match_bits

        def replace_before_scoring(*args, **kwargs):
            self.index.replace("batch", self.definition, [(1, "N"), (3, "N")])
            return match_bits(*args, **kwargs)

        with patch.object(self.index, "_match_bits", side_effect=replace_before_scoring):
            result = self.index.search_by_id("batch", self.definition, 1, threshold=1)
        self.assertEqual(result.hits, (SimilarityHit(2, 1.0),))
        self.assertEqual(self.index.search_by_id("batch", self.definition, 1, threshold=1).hits,
                         (SimilarityHit(3, 1.0),))

    def test_popcount_interval_uses_native_rounded_threshold(self):
        # At these endpoints ceil(query_count*t) or floor(query_count/t) drops a hit.
        for q, n in ((25, 7), (1, 93)):
            with self.subTest(q=q, n=n):
                query = ((1 << q) - 1).to_bytes(16, "little")
                candidate = ((1 << n) - 1).to_bytes(16, "little")
                generation = f"nested-{q}"
                self.db.execute("""
                    INSERT INTO ducksmiles_fingerprints.entries
                    (generation, radius, width, id, bits, popcount)
                    VALUES (?, 2, 128, 1, ?, ?)
                """, [generation, candidate, n])
                exact = min(n, q) / max(n, q)
                for t in (math.nextafter(exact, 0), exact, math.nextafter(exact, 1),
                          math.nextafter(0, 1)):
                    hits = self.index.search_bits(generation, self.definition, query, threshold=t).hits
                    self.assertEqual(hits, (SimilarityHit(1, exact),) if t <= exact else ())

    def test_switching_to_default_writer_preserves_segment_search_results(self):
        segmented = FingerprintIndex(self.db, use_segments=True)
        definition = MorganFingerprint()
        segmented.replace("v1", definition, [(1, "C")])
        self.index.replace("v1", definition, [(4, "O")])
        result = segmented.search("v1", definition, "O", threshold=1, limit=1_000_000)
        self.assertEqual(result.hits, (SimilarityHit(4, 1.0),))
        empty = segmented.search("v1", definition, "C", threshold=1)
        self.assertEqual((empty.hits, empty.candidates_scored), ((), 1))

    def test_partition_bound_prunes_different_elements_at_exact_threshold(self):
        self.index = FingerprintIndex(self.db, use_segments=True)
        definition = MorganFingerprint()
        self.index.replace("elements", definition, [(3, "O"), (2, "C"), (1, "C")])
        result = self.index.search("elements", definition, "C", threshold=1.0)
        self.assertEqual(result.hits, (SimilarityHit(1, 1.0), SimilarityHit(2, 1.0)))
        self.assertEqual(result.candidates_scored, 2)

    def test_partition_bound_includes_half_similarity_and_zero_threshold(self):
        self.index = FingerprintIndex(self.db, use_segments=True)
        definition = MorganFingerprint()
        self.index.replace("one", definition, [(7, "C")])
        bits, = self.db.execute("SELECT morgan_fp_bits('C')").fetchone()
        query = bytearray(bits)
        query[0 if any(bits[32:]) else 32] = 1
        result = self.index.search_bits("one", definition, bytes(query), threshold=0.5)
        self.assertEqual(result.hits, (SimilarityHit(7, 0.5),))
        result = self.index.search_bits("one", definition, bytes(256), threshold=0)
        self.assertEqual(result.hits, (SimilarityHit(7, 0.0),))

    def test_legacy_rows_are_searchable_before_and_after_replacement(self):
        # Recreate the six-column file layout used before segment counts.
        self.db.execute("DROP TABLE ducksmiles_fingerprints.entries")
        self.db.execute("""
            CREATE TABLE ducksmiles_fingerprints.entries (
                generation VARCHAR, radius INTEGER, width INTEGER, id BIGINT, bits BLOB, popcount INTEGER,
                PRIMARY KEY (generation, radius, width, id))
        """)
        self.db.execute("""
            INSERT INTO ducksmiles_fingerprints.entries
            SELECT 'old', 2, 2048, 1, bits, bit_count(bits::BIT)
            FROM (SELECT morgan_fp_bits('C') AS bits)
        """)
        with self.connect() as reader:
            index = FingerprintIndex(reader, use_segments=True)
            definition = MorganFingerprint()
            expected = (SimilarityHit(1, 1.0),)
            self.assertEqual(index.search("old", definition, "C", threshold=1).hits, expected)
            index.replace("old", definition, [(1, "C"), (2, "O")])
            result = index.search("old", definition, "C", threshold=1)
            self.assertEqual((result.hits, result.candidates_scored), (expected, 1))

    def test_replacement_is_atomic_and_visible_after_reopen(self):
        self.index.replace("batch", self.definition, [(1, "CCO")])
        with self.assertRaises(ValueError):
            self.index.replace("batch", self.definition, [(2, "CCO"), (2, "O")])
        with self.connect() as reader:
            self.assertEqual(FingerprintIndex(reader).search("batch", self.definition, "CCO").hits,
                             (SimilarityHit(1, 1.0),))
        self.assertEqual(self.index.replace("batch", self.definition, []), 0)
        self.assertEqual(self.index.search("batch", self.definition, "CCO").hits, ())

    def test_empty_bitsets_follow_native_zero_similarity(self):
        self.index.replace("batch", self.definition, [(1, "CCO")])
        self.db.execute("""
            UPDATE ducksmiles_fingerprints.entries SET bits = ?, popcount = 0
            WHERE generation = 'batch'
        """, [bytes(16)])
        all_hits = self.index.search_bits("batch", self.definition, bytes(16), threshold=0)
        self.assertEqual(all_hits.hits, (SimilarityHit(1, 0.0),))
        above_zero = self.index.search_bits("batch", self.definition, bytes(16), threshold=0.001)
        self.assertEqual(above_zero.hits, ())
        self.assertEqual(above_zero.candidates_scored, 0)

    def test_graph_compares_upper_triangle_and_retains_isolated_vertices(self):
        self.index.replace("sample", self.definition, [(9, "CCO"), (17, "CCO"), (3, "CCO"),
                                                        (-5, "O"), (4, "CCN"), (8, None)])
        built = self.index.build_graph("sample", self.definition, version="g1", threshold=0.9, block_size=2)
        self.assertEqual((built.vertices, built.comparisons, built.edges), (5, 10, 3))
        self.assertEqual(self.index.graph_vertices("g1"), [-5, 3, 4, 9, 17])
        self.assertEqual(self.index.graph_edges("g1", threshold=1.0),
                         [SimilarityEdge(3, 9, 1.0), SimilarityEdge(3, 17, 1.0), SimilarityEdge(9, 17, 1.0)])
        with self.assertRaises(ValueError):
            self.index.graph_edges("g1", threshold=0.5)
        with self.assertRaises(ValueError):
            self.index.build_graph("sample", self.definition, version="g1", threshold=0.9)
        self.index.replace("sample", self.definition, [(1, "CCO")])
        self.assertEqual(self.index.graph_vertices("g1"), [-5, 3, 4, 9, 17])
        self.assertEqual(len(self.index.graph_edges("g1", threshold=0.9)), 3)

    def test_scaffold_sampler_is_stable_across_thread_counts(self):
        self.db.execute("""
            CREATE TABLE library AS SELECT i::BIGINT AS molecule_id,
                CASE i % 2 WHEN 0 THEN 'CCO' ELSE 'c1ccccc1' END AS smiles,
                (i % 7)::VARCHAR AS activity
            FROM range(10000) t(i)
        """)
        sampler = ScaffoldSampler(self.db, "library")
        self.db.execute("SET threads = 1")
        first = sampler.sample(per_stratum=5, seed=87)
        self.db.execute("SET threads = 4")
        repeated = sampler.sample(per_stratum=5, seed=87)
        self.assertEqual(first, repeated)
        self.assertEqual(len(first), 70)
        self.assertEqual(len({(row.scaffold, row.activity) for row in first}), 14)
        self.assertNotEqual(first, sampler.sample(per_stratum=5, seed=88))

    def test_scaffold_split_has_no_overlap_even_for_small_groups(self):
        self.db.execute("""
            CREATE TABLE compounds(molecule_id BIGINT, smiles VARCHAR, activity VARCHAR);
            INSERT INTO compounds VALUES
               (1, 'c1ccccc1', 'active'), (2, 'Cc1ccccc1', 'inactive'),
               (3, 'C1CCCCC1', 'active'), (4, 'O', 'inactive'),
               (5, 'CCO', 'active'), (6, 'C1CCC1', 'inactive'), (7, 'invalid', NULL);
        """)
        sampler = ScaffoldSampler(self.db, "compounds")
        result = sampler.split(train=0.6, validation=0.2, seed=17)
        self.assertEqual(result, sampler.split(train=0.6, validation=0.2, seed=17))
        self.assertEqual(len(result), 7)
        by_id = {record.molecule_id: record for record in result}
        self.assertEqual(by_id[1].partition, by_id[2].partition)
        self.assertEqual(by_id[4].partition, by_id[5].partition)
        self.assertIsNone(by_id[7].partition)
        groups = {}
        for sample in result:
            if sample.scaffold is not None:
                groups.setdefault(sample.scaffold, set()).add(sample.partition)
        self.assertTrue(all(len(partitions) == 1 for partitions in groups.values()))
