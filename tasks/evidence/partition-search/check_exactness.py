"""Check both search paths against a Python set-intersection oracle."""
import math
import os
import random
import sys
from pathlib import Path

import duckdb

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "python"))
from ducksmiles_embedded import FingerprintIndex, MorganFingerprint


def verify(connection):
    segmented = FingerprintIndex(connection, use_segments=True)
    ordinary = FingerprintIndex(connection)
    rng = random.Random(332)
    checked = 0
    for width in (1, 7, 9, 128, 2048, 2049):
        definition = MorganFingerprint(2, width)
        size = (width + 7) // 8
        mask = (1 << width) - 1
        records = [0, 1, 1, mask, mask >> 1, 1 << (width - 1), (1 << min(256, width)) - 1]
        for _ in range(89):
            positions = rng.sample(range(width), rng.randrange(width + 1))
            records.append(sum(1 << position for position in positions))
        rows = []
        for i, value in enumerate(records):
            raw = value.to_bytes(size, "little")
            segments = None
            if width == 2048 and i % 4:
                segments = [int.from_bytes(raw[k:k + 32], "little").bit_count() for k in range(0, 256, 32)]
            rows.append((width, i, raw, value.bit_count(), segments))
        connection.executemany("""
            INSERT INTO ducksmiles_fingerprints.entries
                (generation, radius, width, id, bits, popcount, segment_counts)
            VALUES ('check', 2, ?, ?, ?, ?, ?)
        """, rows)
        for query in records[:7] + rng.sample(records[7:], 6):
            scores = []
            ordinary_bounds = []
            segment_bounds = []
            qcount = query.bit_count()
            section_mask = (1 << 256) - 1
            for i, value in enumerate(records):
                union = (query | value).bit_count()
                score = (query & value).bit_count() / union if union else 0.0
                scores.append((i, score))
                n = value.bit_count()
                larger = max(qcount, n)
                coarse = min(qcount, n) / larger if larger else 0.0
                ordinary_bounds.append(coarse)
                bound = coarse
                if width == 2048 and i % 4:
                    shared = sum(min(((value >> k) & section_mask).bit_count(),
                                     ((query >> k) & section_mask).bit_count())
                                 for k in range(0, width, 256))
                    denominator = qcount + n - shared
                    bound = shared / denominator if denominator else 0.0
                segment_bounds.append(bound)
            scores.sort(key=lambda hit: (-hit[1], hit[0]))
            boundary = scores[12][1]
            thresholds = {0, .5, .7, .9, 1, boundary, math.nextafter(boundary, 0), math.nextafter(boundary, 1)}
            for threshold in sorted(thresholds):
                for limit in (1, 500):
                    expected = [hit for hit in scores if hit[1] >= threshold][:limit]
                    for index, bounds in ((ordinary, ordinary_bounds), (segmented, segment_bounds)):
                        result = index.search_bits("check", definition, query.to_bytes(size, "little"),
                                                   threshold=threshold, limit=limit)
                        if [(hit.molecule_id, hit.score) for hit in result.hits] != expected:
                            raise AssertionError((width, query, threshold, limit))
                        if result.candidates_scored != sum(b >= threshold for b in bounds):
                            raise AssertionError(("candidate count", width, query, threshold))
                        checked += 1
    return checked


if __name__ == "__main__":
    extension = os.environ.get("DUCKSMILES_TEST_EXTENSION", "ducksmiles")
    with duckdb.connect(config={"threads": 1, "allow_unsigned_extensions": bool(os.environ.get("DUCKSMILES_TEST_EXTENSION"))}) as db:
        db.load_extension(extension)
        print(f"{verify(db)} exact-search results matched the Python oracle")
